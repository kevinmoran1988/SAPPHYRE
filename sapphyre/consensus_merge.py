"""Merges all sequences per taxa into single sequence in each gene."""

from __future__ import annotations

import re
from collections import Counter, defaultdict
from csv import DictReader
from itertools import combinations
from multiprocessing import get_context
from os import makedirs, path, listdir
from shutil import rmtree

import wrap_rocks
from msgspec import Struct
from needletail import parse_fastx_file, parse_fastx_string
from sapphyre_tools import NtBatchScanner, bio_revcomp, find_index_pair, get_overlap, translate
from .utils.common import is_genome_by_flag, log_worker_errors, run_root, expand_input_taxa, sequence_region, set_taxa_log, stage_outcome
from .utils.checkpoint import FlatFolder, ensure_available, seal

from .utils.core import log_step, logerr, logv, reset_elapsed
from .utils.isoform_shape import shape as isoform_shape
from .utils.parsers import make_nt_name, parse_fasta, write_fasta

IUPAC_COMBINATIONS = {
    "A": "A", "C": "C", "G": "G", "T": "T",
    "AG": "R", "CT": "Y", "CG": "S", "AT": "W", "GT": "K", "AC": "M",
    "CGT": "B", "AGT": "D", "ACT": "H", "ACG": "V", "ACGT": "N",
}
NT_FILTER_ORDER = ('A','C','G','T','R','Y','K','M','S','W','B','D','H','V','N')
NT_ALLOWED = frozenset((*NT_FILTER_ORDER, "-"))
NT_ORDER_INDEX = {nt: i for i, nt in enumerate(NT_FILTER_ORDER)}


# Row-end fix (reads mode). A BATH hit can run past an exon end when the bases there code the amino acid the profile
# expects next, so a row's last bases can be intron. The genome past a row end is read from the row's own reads (their
# raw bases beyond the hit): an intron start GTRAG inside the row's last ROWEND_WIN bases marks the bases from its G on
# as intron, removed as whole codons or masked to N in a partly kept codon. A base only one read holds within the first
# or last ROWEND_WIN bases that differs from that genome is masked to N. Trialled on copies of nine datasets, 2026-11-06.
ROWEND_WIN = 6
ROWEND_MORE = 20
ROWEND_MIN_READS = 3
ROWEND_AGREE = 0.7
ROWEND_DONOR = re.compile(r"GT[AG]AG")
# Read-edge trim: a read's bases within ROWEND_EDGE of its raw ends do not vote. A base that no read holds that far
# in is masked to N; one that such reads exist for but none of them carries becomes their majority. Short-insert
# libraries put wrong bases and short intron overhangs on read edges, often where no read runs past the row end.
ROWEND_EDGE = 5
READ_BATCH = 500_000


_FETCH_SCANNER = None


def _scan_batch(job):
    db_path, key = job
    found = {}
    _FETCH_SCANNER.scan_into(wrap_rocks.RocksDB(db_path, read_only=True).get_bytes(key), found)
    return found


def fetch_reads(sample_dir, ids, processes=1):
    """Raw reads by id from the sample's prepared read store, reading only the batches that hold them.

    get_bytes holds the GIL, so batches are read in forked workers, not threads.
    """
    global _FETCH_SCANNER
    db_path = path.join(sample_dir, "sequences", "nt")
    if not ids or not path.isdir(db_path):
        return {}
    db = wrap_rocks.RocksDB(db_path, read_only=True)
    batches = [b for b in str(db.get("getall:batches")).split(",") if b]
    keys = [f"ntbatch:{batches[i]}" for i in sorted({(n - 1) // READ_BATCH for n in ids}) if i < len(batches)]
    found = {}
    _FETCH_SCANNER = NtBatchScanner(list(ids))
    try:
        if processes > 1 and len(keys) > 1:
            with get_context("fork").Pool(min(processes, len(keys))) as pool:
                for part in pool.imap_unordered(_scan_batch, [(db_path, k) for k in keys]):
                    found.update(part)
        else:
            for k in keys:
                _FETCH_SCANNER.scan_into(db.get_bytes(k), found)
    finally:
        _FETCH_SCANNER = None
    if len(found) < len(ids):
        missing = [n for n in ids if n not in found]
        scanner = NtBatchScanner(missing)
        for b in batches:
            scanner.scan_into(db.get_bytes(f"ntbatch:{b}"), found)
    return found  # raw bytes; fix_row_ends decodes the few it uses


def _read_id(node):
    head = node.split("_")[0]
    return int(head) if head.isdigit() else None


def _file_read_ids(nt_file):
    """Read ids in one merge-input nt file, from its headers alone."""
    out = []
    for record in parse_fastx_file(nt_file):
        header = record.id
        fields = header.split("|")
        if not header.endswith(".") and len(fields) > 3:
            rid = _read_id(fields[3])
            if rid is not None:
                out.append(rid)
    return out


def _rowend_majority(conts, n):
    out = []
    for j in range(n):
        c = Counter(x[j] for x in conts if len(x) > j)
        tot = sum(c.values())
        base, k = c.most_common(1)[0] if c else ("?", 0)
        out.append(base if tot >= ROWEND_MIN_READS and k / tot >= ROWEND_AGREE else "?")
    return "".join(out)


def fix_row_ends(row, group, raw_reads):
    """The row with its end intron bases removed, single-read edge bases that disagree with the genome masked, and
    bases held only near read edges masked or replaced (read-edge trim).

    Returns (row, codon indices to remove from the aa row, [(action, codon index, bases)]).
    """
    cols = [i for i, x in enumerate(row) if x != "-"]
    n = len(cols)
    if not n or not raw_reads:
        return row, set(), []
    placed, everyone = [], []  # placed: reads on their raw read; everyone: (sequence, raw read or None, offset)
    for node in group:
        q = node.sequence
        rid = _read_id(node.node)
        r0 = raw_reads.get(rid) if rid is not None else None
        hit = None
        if r0:
            r0 = (r0.decode() if isinstance(r0, bytes) else r0).upper()
            part = q.replace("-", "")
            for o in (r0, bio_revcomp(r0)):
                p = o.find(part)
                if p >= 0:
                    hit = (q, o, p)
                    break
        everyone.append(hit or (q, None, 0))
        if hit:
            placed.append(hit)
    edge = _edge_trim(row, everyone)
    if n < 2 * ROWEND_WIN + ROWEND_MORE or not placed:
        return _apply_row_fixes(row, set(), set(), edge)
    # only reads covering the first or last ROWEND_WIN columns enter the genome windows and depths below
    ends = cols[:ROWEND_WIN] + cols[n - ROWEND_WIN:]
    placed = [x for x in placed if any(len(x[0]) > c and x[0][c] != "-" for c in ends)]
    if not placed:
        return _apply_row_fixes(row, set(), set(), edge)

    def depth(c):
        return sum(1 for q, _, _ in placed if len(q) > c and q[c] != "-")

    def genome(c, forward):
        conts = []
        for q, o, p in placed:
            if len(q) <= c or q[c] == "-":
                continue
            i = c - q[:c].count("-")
            conts.append(o[p + i:p + i + ROWEND_WIN + ROWEND_MORE] if forward
                         else o[max(0, p + i - ROWEND_WIN - ROWEND_MORE + 1):p + i + 1][::-1])
        conts = [x for x in conts if len(x) >= (ROWEND_WIN + 6 if forward else ROWEND_WIN + 13)]
        g = _rowend_majority(conts, ROWEND_WIN + ROWEND_MORE)
        return (g if forward else g[::-1]), len(conts)

    cut, mask = set(), set()
    g, k = genome(cols[n - ROWEND_WIN], True)
    if k >= ROWEND_MIN_READS and "?" not in g[:ROWEND_WIN]:
        hits = [j for j in range(ROWEND_WIN) if ROWEND_DONOR.match(g, j)]
        c0 = hits[0] if len(hits) == 1 else None
        if c0 is not None:
            cut = set(cols[n - ROWEND_WIN + c0:])
        for j in range(c0 if c0 is not None else ROWEND_WIN):
            c = cols[n - ROWEND_WIN + j]
            if depth(c) == 1 and g[j] != row[c]:
                mask.add(c)
    g, k = genome(cols[ROWEND_WIN - 1], False)
    if k >= ROWEND_MIN_READS and "?" not in g[-ROWEND_WIN:]:
        for j in range(ROWEND_WIN):
            c = cols[j]
            if depth(c) == 1 and g[len(g) - ROWEND_WIN + j] != row[c]:
                mask.add(c)
    return _apply_row_fixes(row, cut, mask, edge)


def _edge_trim(row, reads):
    """Read-edge trim: {column: new base, or N} for row bases that no read holds ROWEND_EDGE or more bases from its
    raw read's ends. reads: (sequence, raw read or None, offset of the sequence in the raw read); without a raw read
    the aligned ends count as the read's ends."""
    inner, covered = defaultdict(Counter), set()
    for q, o, p in reads:
        rcols = [c for c, x in enumerate(q) if x != "-"]
        size = len(o) if o is not None else len(rcols)
        off = p if o is not None else 0
        for j, c in enumerate(rcols):
            b = q[c]
            if b not in "ACGT":
                continue
            covered.add(c)
            if min(off + j, size - 1 - off - j) >= ROWEND_EDGE:
                inner[c][b] += 1
    out = {}
    for c in covered:
        b = row[c] if c < len(row) else "-"
        if b not in "ACGT" or b in inner[c]:
            continue
        out[c] = inner[c].most_common(1)[0][0] if inner[c] else "N"
    return out


def _apply_row_fixes(row, cut, mask, edge):
    """Apply intron cuts, genome masks and read-edge trim to the row. Returns (row, codons to drop, changes)."""
    if not cut and not mask and not edge:
        return row, set(), []
    out, drop_codons, changes = list(row), set(), []
    for cd in sorted({c // 3 for c in cut}):
        covered = [c for c in range(3 * cd, 3 * cd + 3) if c < len(row) and row[c] != "-"]
        gone = [c for c in covered if c in cut]
        if gone and len(gone) == len(covered):
            for c in gone:
                out[c] = "-"
            drop_codons.add(cd)
            changes.append(("codon removed", cd, "".join(row[c] for c in gone)))
        else:
            for c in gone:
                out[c] = "N"
            changes.append(("cut to N", cd, "".join(row[c] for c in gone)))
    for c in sorted(mask):
        out[c] = "N"
        changes.append(("mask", c // 3, row[c]))
    for c, b in sorted(edge.items()):
        if c in cut or c in mask:
            continue
        cd = c // 3
        if b != "N" and any(out[i] not in "ACGT" for i in range(3 * cd, min(3 * cd + 3, len(out))) if i != c):
            b = "N"  # the residue can only be retranslated from a plain codon, so mask instead of replacing
        out[c] = b
        changes.append(("edge mask" if b == "N" else "edge change", cd, f"{row[c]}>{b}"))
    return "".join(out), drop_codons, changes


def get_IUPAC(combination_set):
    """Return the IUPAC ambiguity code for a set of nucleotides."""
    return IUPAC_COMBINATIONS.get(
        "".join(sorted(c for c in combination_set if c != "-")), "N"
    )


def build_weighted_columns(nodes, start=0, end=None):
    """Aggregate weighted per-column character counts over active node spans."""
    if not nodes:
        return [], []

    if end is None:
        end = len(nodes[0].sequence)

    span = end - start
    counts_by_col = [{} for _ in range(span)]
    totals = [0] * span

    cbc = counts_by_col
    tot = totals
    for node in nodes:
        node_start = max(start, node.start)
        node_end = min(end, node.end)
        if node_start >= node_end:
            continue

        count = node.count
        offset = node_start - start
        for nt in node.sequence[node_start:node_end]:
            column_counts = cbc[offset]
            column_counts[nt] = column_counts.get(nt, 0) + count
            tot[offset] += count
            offset += 1

    return counts_by_col, totals




def expand_region(original, expansion):
    """Return the union of two (start, end) spans."""
    return min(original[0], expansion[0]), max(original[1], expansion[1])


def disperse_into_overlap_groups(taxa_pair, min_overlap=3):
    """Split sorted nodes into groups that share MSA overlap."""
    result = []
    current_group = []
    current_region = None

    for sequence in taxa_pair:
        if (
            current_region is None
            or get_overlap(
                sequence.start, sequence.end,
                current_region[0], current_region[1], min_overlap,
            ) is None
        ):
            if current_group:
                result.append(current_group)
            current_region = (sequence.start, sequence.end)
            current_group = [sequence]
        else:
            current_group.append(sequence)
            current_region = expand_region(current_region, (sequence.start, sequence.end))

    if current_group:
        result.append(current_group)
    return result


class Node(Struct):
    header: str
    node: str
    sequence: str
    count: int
    start: int
    end: int


def get_header_parts(nodes):
    """Return (node_part, ref_part, taxa) from a list of nodes."""
    node_part = "&&".join(node.node for node in nodes)
    ref_part = Counter(node.header.split("|")[1] for node in nodes).most_common(1)[0][0]
    return node_part, ref_part, nodes[0].header.split("|")[2]


def get_node_gff_info(node, node_to_gff_data):
    """Return (parent, start, end, strand) for a node, with fallbacks."""
    normalized = node.strip()
    lookup_keys = [normalized]
    if "&&" in normalized:
        lookup_keys.extend(part.strip() for part in normalized.split("&&") if part.strip())

    seen = set()
    for key in lookup_keys:
        if key in seen:
            continue
        seen.add(key)
        gff_data = node_to_gff_data.get(key)
        if gff_data is None and "_" in key:
            gff_data = node_to_gff_data.get(key.split("_", 1)[0])
        if gff_data is None:
            continue
        parent = gff_data[0]
        start = int(gff_data[1])
        end = int(gff_data[2]) if len(gff_data) >= 3 else None
        strand = gff_data[3] if len(gff_data) >= 4 else None
        return parent, start, end, strand

    return None, None, None, None


def _rows_across_scaffolds(resolve_entries, node_to_gff_data):
    """{cluster_index: its scaffolds, sorted} for each row whose records lie on more than one scaffold. A row is one gene
    copy, so such a row is not allowed."""
    split = {}
    for cluster_index, _coverage, node_set, _pseudo_tag, _raw_line in resolve_entries:
        parents = {get_node_gff_info(f"{n}", node_to_gff_data)[0] for n in node_set} - {None}
        if len(parents) > 1:
            split[cluster_index] = sorted(parents)
    return split


def get_group_gff_coords_and_strand(nodes, node_to_gff_data):
    """Compute merged genomic coordinate span and strand from grouped nodes."""
    starts = []
    ends = []
    strands = Counter()

    for node in nodes:
        _, start, end, strand = get_node_gff_info(node.node, node_to_gff_data)
        if start is None:
            continue
        starts.append(start)
        if end is not None:
            ends.append(end)
        if strand in {"+", "-"}:
            strands[strand] += 1

    if not starts:
        return "0-0", "+"

    gff_start = min(starts)
    gff_end = max(ends) if ends else max(starts)
    gff_strand = "+" if strands["+"] >= strands["-"] else "-"
    return f"{gff_start}-{gff_end}", gff_strand


def do_consensus(nodes, threshold):
    """Build AA consensus sequence from overlapping nodes."""
    if not nodes:
        return ""

    length = len(nodes[0].sequence)
    consensus = []
    ap = consensus.append
    counts_by_col, totals = build_weighted_columns(nodes, 0, length)

    for counts, total in zip(counts_by_col, totals):
        if total == 0:
            ap("-")
            continue

        if counts.get("-", 0) / total > 0.5:
            ap("-")
            continue

        max_nt = None
        max_count = 0
        nfilt = 0
        for nt, c in counts.items():
            if nt == "-":
                continue
            if nfilt == 0 or c > max_count:
                max_nt = nt
                max_count = c
            nfilt += 1

        if nfilt == 0:
            ap("-")
        elif max_count / total > threshold:
            ap(max_nt)
        elif nfilt == 1:
            ap(max_nt)
        else:
            ap("X")

    return "".join(consensus)


def detect_ambig_with_gaps(nodes, gap_percentage=0.25):
    """Identify contiguous ambiguous regions where gap-heavy columns cluster."""
    if not nodes:
        return []

    length = len(nodes[0].sequence)
    indices = []
    prev_target = False
    counts_by_col, totals = build_weighted_columns(nodes, 0, length)

    for i, (counts, total) in enumerate(zip(counts_by_col, totals)):
        if total == 0:
            continue

        if prev_target and "-" in counts and len(counts) == 1:
            indices.append((i, False))
            prev_target = True
            continue

        prev_target = False

        if "-" in counts and len(counts) > 1:
            if counts["-"] / total >= gap_percentage:
                indices.append((i, True))
                prev_target = True

    if not indices:
        return []

    flag_start = flag_end = None
    flag_regions = []
    start = end = None
    regions = []

    for index, flag in indices:
        if flag:
            if flag_start is None:
                flag_start = flag_end = index
            elif flag_end + 1 == index:
                flag_end = index
            else:
                flag_regions.append((flag_start, flag_end))
                flag_start = flag_end = index
        elif flag_end is not None:
            flag_regions.append((flag_start, flag_end))
            flag_start = flag_end = None

        if start is None:
            start = end = index
        elif end + 1 == index:
            end = index
        else:
            regions.append(((start, end), flag_regions))
            start = end = index
            flag_regions = []

    if start is not None:
        if flag_start is not None:
            flag_regions.append((flag_start, flag_end))
        regions.append(((start, end), flag_regions))

    return regions


def _build_merge_header(raw_gene, merge_nodes, is_genome, is_gfm, cluster_index, node_to_gff_data, threshold_group=None):
    """Build the merged FASTA header for AA or NT output."""
    new_node, new_ref, old_taxa = get_header_parts(merge_nodes)
    if is_genome:
        coords, strand = get_group_gff_coords_and_strand(merge_nodes, node_to_gff_data)
        cluster_suffix = f"|clus_{cluster_index}" if (is_gfm or is_genome) and cluster_index is not None else ""
        return new_node, f"{raw_gene}|{new_ref}|{old_taxa}|{new_node}|{coords}|{strand}{cluster_suffix}"
    total = sum(node.count for node in (threshold_group or merge_nodes))
    return new_node, f"{raw_gene}|{new_ref}|{old_taxa}|{new_node}|{total}"


# Set before the merge pool is forked so workers inherit the jobs rather than
# pulling every one through a manager process.
_MERGE_JOBS = None
_MERGE = None


def _row_name(name, suffix):
    """name with its .aa.fa / .nt.fa part swapped for suffix and any .gz dropped"""
    base = name.removesuffix(".gz")
    for ext in (".aa.fa", ".nt.fa"):
        if ext in base:
            base = base.replace(ext, suffix)
    return base


class RowsTable:
    """exonfill's rows in its per-taxon tables (exonfill_place.write_rows, format 2): rows.tsv and exons.tsv in
    the rows folder, read once; each gene's MSA widened for its rows is rebuilt from exonfill's own aa / nt.
    Holds only plain data, so forked merge workers share it."""

    def __init__(self, folder):
        from .outlier.exonfill_place import ROWS_TABLE, EXONS_TABLE
        self.folder = folder.folder
        self.widening, self.rows, self.exons = {}, defaultdict(dict), defaultdict(list)
        for line in folder.lines(ROWS_TABLE):
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if f[0] == "W":
                self.widening[f[1]] = (int(f[2]), {int(a): int(n) for a, n in (x.split(":") for x in f[3].split(",") if x)})
            elif f[0] == "R":
                self.rows[f[1]][f[2]] = (f[3], f[4], f[5], f[6])
        for line in folder.lines(EXONS_TABLE):
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            self.exons[f[0]].append(f[1:])
        base = path.dirname(self.folder)
        self.aa, self.nt = FlatFolder(path.join(base, "aa")), FlatFolder(path.join(base, "nt"))

    @staticmethod
    def gene_of(aa_gene):
        return aa_gene.removesuffix(".gz").split(".aa.fa")[0]

    def widened(self, aa_gene, nt_gene):
        """(aa records, nt records) of the gene's MSA widened for its rows, as exonfill wrote them before format 2."""
        from .outlier.exonfill_place import _widening_from
        width, need = self.widening[self.gene_of(aa_gene)]
        widen = _widening_from(need, width)[1]
        aa = [(r.id, widen(r.seq)) for r in parse_fastx_string(self.aa.read(aa_gene.removesuffix(".gz")).decode())]
        nt = dict((r.id, r.seq) for r in parse_fastx_string(self.nt.read(nt_gene.removesuffix(".gz")).decode()))
        return aa, [(h, widen(x, 3)) for h, x in nt.items()]


def _open_rows(rows_dir):
    """exonfill's rows folder: a RowsTable for format 2, else the FlatFolder of per-gene files (earlier runs)."""
    from .outlier.exonfill_place import ROWS_TABLE
    folder = FlatFolder(rows_dir)
    return RowsTable(folder) if ROWS_TABLE in folder else folder


def _row_records(rows, name, suffix):
    """(header, sequence) of name's suffix file in exonfill's rows folder (a FlatFolder: loose or
    sealed, gzipped or not)"""
    for record in parse_fastx_string(rows.read(_row_name(name, suffix)).decode()):
        yield record.id, record.seq


def _read_rows(rows, aa_gene, nt_gene):
    """A gene's isoforms as exonfill wrote them (exonfill_place.write_rows): {cluster index:
    (aligned aa, aligned nt, exact protein, exact CDS)} and {(cluster index, record): (first,
    last residue)}; None when it wrote none for the gene. rows: the rows folder as a FlatFolder."""
    if isinstance(rows, RowsTable):
        gene = rows.gene_of(aa_gene)
        if gene not in rows.rows:
            return None
        residues = {}
        for f in rows.exons[gene]:
            first, last = int(f[6]), int(f[7])
            old = residues.get((f[0], f[2]))
            residues[(f[0], f[2])] = (first, last) if old is None else (min(old[0], first), max(old[1], last))
        return dict(rows.rows[gene]), residues
    if _row_name(aa_gene, ".rows.aa.fa") not in rows:
        return None
    by_ck = lambda name, suffix: {h.rsplit("|clus_", 1)[1]: x for h, x in _row_records(rows, name, suffix)}
    aa, nt = by_ck(aa_gene, ".rows.aa.fa"), by_ck(nt_gene, ".rows.nt.fa")
    pep, cds = by_ck(aa_gene, ".pep.fa"), by_ck(nt_gene, ".cds.fa")
    rows_ = {ck: (aa[ck], nt[ck], pep[ck], cds[ck]) for ck in aa}
    residues = {}
    for line in rows.lines(f"{aa_gene.split('.aa.fa')[0]}.exons.tsv"):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        first, last = int(f[6]), int(f[7])
        old = residues.get((f[0], f[2]))
        residues[(f[0], f[2])] = (first, last) if old is None else (min(old[0], first), max(old[1], last))
    return rows_, residues


def _row_spans(rows):
    """{(gene, cluster index, record): (start, end)}: where each isoform's exons on a record lie.
    rows: the rows folder as a FlatFolder."""
    out = {}
    if isinstance(rows, RowsTable):
        for gene, lines in rows.exons.items():
            for f in lines:
                key, s, e = (gene, f[0], f[2]), int(f[3]), int(f[4])
                old = out.get(key)
                out[key] = (s, e) if old is None else (min(old[0], s), max(old[1], e))
        return out
    for fn in rows.listdir():
        if not fn.endswith(".exons.tsv"):
            continue
        gene = fn.removesuffix(".exons.tsv").split(".")[0]
        for line in rows.lines(fn):
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            key, s, e = (gene, f[0], f[2]), int(f[3]), int(f[4])
            old = out.get(key)
            out[key] = (s, e) if old is None else (min(old[0], s), max(old[1], e))
    return out


def _row_nodes(row):
    return [n.strip() for n in row["nodes_in_cluster"].split("; ") if n.strip()]


def _suffix_rank(cluster_index):
    suffix = cluster_index.split("_", 1)[1]
    return (0, int(suffix), "") if suffix.isdigit() else (1, 0, suffix)


def _retype_against(alt_nodes, base_nodes, gff_data):
    """exonfill_place._alt_label against a new base: N-/C-terminal when the alternative's
    own exons hold the pair's first or last exon, else IMX; None when it has no own exon."""
    base_set = set(base_nodes)
    own = [n for n in alt_nodes if n not in base_set and n in gff_data]
    exons = [n for n in set(alt_nodes) | base_set if n in gff_data]
    if not own or not exons:
        return None
    if gff_data[own[0]][3] == "+":
        key = lambda n: gff_data[n][1]
    else:
        key = lambda n: -gff_data[n][2]
    # an own exon holds an end only by reaching past every other exon; level is not past
    lo, hi = min(map(key, exons)), max(map(key, exons))
    own_set = set(own)
    if any(key(n) == lo for n in own) and not any(key(n) == lo for n in exons if n not in own_set):
        return "N-terminal"
    if any(key(n) == hi for n in own) and not any(key(n) == hi for n in exons if n not in own_set):
        return "C-terminal"
    return "IMX"


_ALTERNATIVE_TYPES = frozenset(("N-terminal", "C-terminal", "IMX"))


def _label_unlabelled_bases(rows):
    """A group whose alternatives were placed by exonfill could keep an untyped root row;
    that row becomes the group's BASE. Returns the (gene, cluster index) pairs labelled."""
    groups = defaultdict(list)
    for row in rows:
        groups[(row["gene"], row["cluster_index"].split("_", 1)[0])].append(row)
    labelled = []
    for (gene, root), members in groups.items():
        base = next((r for r in members if r["cluster_index"] == root), None)
        if base is None or base["isoform_type"]:
            continue
        if any(r["isoform_type"] in _ALTERNATIVE_TYPES for r in members if r is not base):
            base["isoform_type"] = "BASE"
            labelled.append((gene, root))
    return labelled


def _promote_failed_bases(rows, min_coverage, gff_data):
    """A base row under the merge coverage floor whose group has an alternative above it
    would leave its alternatives typed against a dropped row. The best passing alternative
    becomes the BASE and its passing siblings are retyped against it; the old base is
    untyped and still dropped at the floor. Returns (gene, old base, promoted, retyped)."""
    groups = defaultdict(list)
    for row in rows:
        groups[(row["gene"], row["cluster_index"].split("_", 1)[0])].append(row)
    promoted = []
    for (gene, _), members in groups.items():
        base = next((r for r in members if "_" not in r["cluster_index"]), None)
        if base is None or float(base["cluster_coverage"]) >= min_coverage:
            continue
        passing = [r for r in members if r is not base and float(r["cluster_coverage"]) >= min_coverage]
        if not passing:
            continue
        new = min(passing, key=lambda r: (-float(r["cluster_coverage"]), _suffix_rank(r["cluster_index"])))
        others = [r for r in passing if r is not new]
        base["isoform_type"] = ""
        new["isoform_type"] = "BASE" if others else ""
        new_nodes = _row_nodes(new)
        retyped = []
        for r in others:
            label = _retype_against(_row_nodes(r), new_nodes, gff_data)
            if label:
                r["isoform_type"] = label
            retyped.append((r["cluster_index"], r["isoform_type"]))
        promoted.append((gene, base["cluster_index"], new["cluster_index"], retyped))
    return promoted


def _keep_under_floor(rows, min_coverage):
    """Rows under the coverage floor in a group where another row passes are kept,
    untyped, and tagged: their pseudogene tag, or low_coverage. Returns their keys."""
    groups = defaultdict(list)
    for row in rows:
        groups[(row["gene"], row["cluster_index"].split("_", 1)[0])].append(row)
    kept = set()
    for members in groups.values():
        low = [r for r in members if float(r["cluster_coverage"]) < min_coverage]
        if not low or len(low) == len(members):
            continue
        for r in low:
            r["isoform_type"] = ""
            r["pseudogenic"] = r.get("pseudogenic", "").strip() or "low_coverage"
            kept.add((r["gene"], r["cluster_index"]))
    return kept


def _merge_job(index):
    """Merge one gene. Runs in a forked consensus-merge worker."""
    return _MERGE.do_gene(*_MERGE_JOBS[index])


class ConsensusMerge:
    def __init__(
        self, aa_gene_input, nt_gene_input, aa_gene_output, nt_gene_output,
        is_genome, is_gfm, compress, debug, threshold, req_seq_coverage,
        node_to_gff_data, resolve_clusters, rows=None, exact_output=None,
        kept_under_floor=frozenset(), raw_reads=None,
    ):
        self.aa_gene_input = aa_gene_input
        self.nt_gene_input = nt_gene_input
        self.aa_gene_output = aa_gene_output
        self.nt_gene_output = nt_gene_output
        self.compress = compress
        self.debug = debug
        self.threshold = threshold
        self.is_gfm = is_gfm
        self.is_genome = is_genome
        self.req_seq_coverage = req_seq_coverage
        self.node_to_gff_data = node_to_gff_data
        self.resolve_clusters = resolve_clusters
        self.rows = rows  # exonfill's rows folder as a FlatFolder, or None
        self.exact_output = exact_output
        self.kept_under_floor = kept_under_floor
        # reads mode: raw reads by id for the row-end fix; None turns the fix off
        self.raw_reads = raw_reads

    @log_worker_errors
    def do_gene(self, aa_gene, nt_gene):
        """Process a single gene: cluster, consensus-merge, and output."""
        raw_gene = aa_gene.split(".")[0]

        aa_gene_path = path.join(self.aa_gene_input, aa_gene)
        nt_gene_path = path.join(self.nt_gene_input, nt_gene)
        # exonfill's own isoforms, in its MSA widened for them
        got = _read_rows(self.rows, aa_gene, nt_gene) if self.rows and self.is_genome else None
        row_seqs, row_residues = got if got else ({}, {})
        aa_records, nt_records = parse_fasta(aa_gene_path), parse_fasta(nt_gene_path)
        if got and isinstance(self.rows, RowsTable):
            aa_records, nt_records = self.rows.widened(aa_gene, nt_gene)
            aa_gene_path = f"{path.join(path.dirname(self.rows.folder), 'aa', aa_gene)} (widened)"
            nt_gene_path = f"{path.join(path.dirname(self.rows.folder), 'nt', nt_gene)} (widened)"
        elif got:
            aa_records, nt_records = _row_records(self.rows, aa_gene, ".aa.fa"), _row_records(self.rows, nt_gene, ".nt.fa")
            aa_gene_path = path.join(self.rows.folder, _row_name(aa_gene, ".aa.fa"))
            nt_gene_path = path.join(self.rows.folder, _row_name(nt_gene, ".nt.fa"))
        exact_out = []

        aa_out = []
        aa_candidates = []
        try:
            for header, seq in aa_records:
                if header.endswith("."):
                    aa_out.append((header, seq))
                else:
                    fields = header.split("|")
                    if len(fields) < 6:
                        print(f"Warning: Malformed header in {raw_gene}: {header}. Skipping sequence.")
                        continue
                    try:
                        count = int(fields[5])
                    except (ValueError, IndexError):
                        print(f"Warning: Bad header format in {raw_gene}, sequence {header}. Defaulting count to 1.")
                        count = 1
                    aa_candidates.append(
                        Node(header, fields[3], seq, count, *find_index_pair(seq, "-"))
                    )
        except (ValueError, OSError):
            logerr(f"Error parsing AA FASTA for {raw_gene} ({aa_gene_path})")
            return raw_gene, [], [], [], set(), [], []

        nt_out = []
        candidates = []
        move_log = []
        rowend_log = []
        cluster_coords = []
        merged_aa_nodes = set()
        module_positions = []
        try:
            for header, seq in nt_records:
                fields = header.split("|")
                if len(fields) < 6:
                    print(f"Warning: Malformed header in {raw_gene}: {header}. Skipping sequence.")
                    continue
                try:
                    count = int(fields[5])
                except (ValueError, IndexError):
                    print(f"Warning: Bad header format in {raw_gene}, sequence {header}. Defaulting count to 1.")
                    count = 1
                candidates.append(
                    Node(header, fields[3], seq, count, *find_index_pair(seq, "-"))
                )
        except (ValueError, OSError):
            logerr(f"Error parsing NT FASTA for {raw_gene} ({nt_gene_path})")
            return raw_gene, [], [], [], set(), [], []

        this_cluster_csv = []
        module_node_ids = set()
        use_cluster_iter = self.is_gfm or self.is_genome
        if not use_cluster_iter:
            final_clusters = [(None, None)]
        else:
            resolve_entries = self.resolve_clusters.get(aa_gene, [])
            if not resolve_entries:
                alt_key = aa_gene + ".gz" if not aa_gene.endswith(".gz") else aa_gene.removesuffix(".gz")
                resolve_entries = self.resolve_clusters.get(alt_key, [])

            final_clusters = []
            kept_rows = set()
            # a row is one gene copy: a row whose exons sit on more than one scaffold is not allowed
            split_rows = _rows_across_scaffolds(resolve_entries, self.node_to_gff_data)
            for cluster_index, parents in sorted(split_rows.items()):
                print(f"Warning: {raw_gene} row {cluster_index} has exons on {len(parents)} scaffolds "
                      f"({', '.join(parents)}); row dropped.")
            for cluster_index, coverage, node_set, pseudo_tag, raw_line in resolve_entries:
                if cluster_index in split_rows:
                    continue
                if coverage < self.req_seq_coverage:
                    if (raw_line.split(",", 1)[0], cluster_index) not in self.kept_under_floor:
                        continue
                    kept_rows.add(cluster_index)

                cluster_nodes = {f"{n}" for n in node_set}
                if cluster_nodes:
                    final_clusters.append((cluster_nodes, cluster_index))

            for _cluster_index, _coverage, _node_set, _pseudo_tag, raw_line in resolve_entries:
                if _cluster_index not in split_rows:
                    this_cluster_csv.append(raw_line)

            iso_sets_by_base = defaultdict(dict)
            for c_nodes, c_index in final_clusters:
                if c_index not in kept_rows:
                    iso_sets_by_base[str(c_index).split("_", 1)[0]][c_index] = c_nodes
            for isos in iso_sets_by_base.values():
                if len(isos) < 2:
                    continue
                shared = set.intersection(*(set(s) for s in isos.values()))
                module_node_ids |= set().union(*isos.values()) - shared

            if not final_clusters:
                return raw_gene, [], cluster_coords, this_cluster_csv, set(), [], []

        for cluster_set, cluster_index in final_clusters:
            # the row's own copies: the k-mer moves below change them
            aa_subset = [Node(n.header, n.node, n.sequence, n.count, n.start, n.end)
                         for n in aa_candidates if cluster_set is None or n.node in cluster_set]
            if not aa_subset:
                continue
            aa_subset.sort(key=lambda x: x.start)

            if cluster_index in row_seqs:
                # exonfill's isoform for the row, as it stands
                new_node, new_header = _build_merge_header(
                    raw_gene, list(aa_subset), self.is_genome, self.is_gfm,
                    cluster_index, self.node_to_gff_data, aa_subset,
                )
                row_aa, row_nt, pep, cds = row_seqs[cluster_index]
                non_gap = len(row_aa) - row_aa.count("-")
                # recovered exons keep their stops as '*'
                if non_gap and (row_aa.count("X") + row_aa.count("*")) / non_gap > 0.15:
                    continue
                aa_out.append((new_header, row_aa))
                nt_out.append((new_header, row_nt))
                exact_out.append((new_header, pep, cds))
                for node in aa_subset:
                    merged_aa_nodes.add(node.node.strip())
                    if node.node in module_node_ids and (cluster_index, node.node) in row_residues:
                        module_positions.append((cluster_index, node.node, *row_residues[(cluster_index, node.node)]))
                continue

            if use_cluster_iter:
                aa_overlap_groups = [aa_subset]
            else:
                aa_overlap_groups = disperse_into_overlap_groups(
                    aa_subset, 0 if self.is_genome else 3
                )

            final_aa_overlap_groups = [(group, "") for group in aa_overlap_groups]
            move_record = defaultdict(list)

            for group in aa_overlap_groups:
                gap_regions = detect_ambig_with_gaps(group)
                for gap_region, kmers in gap_regions:
                    for ki in range(len(kmers) - 1, 0, -1):
                        kmer_right_start, kmer_right_end = kmers[ki]
                        kmer_left_start, kmer_left_end = kmers[ki - 1]

                        if (kmer_left_end - kmer_left_start) != (kmer_right_end - kmer_right_start):
                            continue

                        left_consensus = set()
                        check_again = []
                        for ni, node in enumerate(group):
                            if get_overlap(node.start, node.end, gap_region[0], gap_region[1], 0) is not None:
                                kmer = "".join(
                                    c for c in node.sequence[kmer_left_start:kmer_left_end + 1] if c != "-"
                                )
                                if kmer:
                                    left_consensus.add(kmer)
                                else:
                                    check_again.append(ni)

                        for ni in check_again:
                            node = group[ni]
                            right_kmer = node.sequence[kmer_right_start:kmer_right_end + 1].replace("-", "")
                            if right_kmer in left_consensus:
                                this_seq = list(node.sequence)
                                for x, j in zip(
                                    range(kmer_right_start, kmer_right_end + 1),
                                    range(kmer_left_start, kmer_left_end + 1),
                                ):
                                    this_seq[j] = this_seq[x]
                                    this_seq[x] = "-"
                                    move_record[node.header].append((j, x))
                                node.sequence = "".join(this_seq)
                                node.start, node.end = find_index_pair(node.sequence, "-")

            # Apply moves to NT candidates
            candidates_subset = [Node(n.header, n.node, n.sequence, n.count, n.start, n.end)
                                 for n in candidates if cluster_set is None or n.node in cluster_set]
            if use_cluster_iter:
                # order NT like the AA group, which is sorted before the moves and not after
                candidates_subset.sort(key=lambda x: x.start)
            for node in candidates_subset:
                moves = move_record[node.header]
                if moves:
                    triplets = [node.sequence[i:i + 3] for i in range(0, len(node.sequence), 3)]
                    for j, x in moves:
                        triplets[j] = triplets[x]
                        triplets[x] = "---"
                    if self.debug:
                        move_log.append((node.header + "_Before", node.sequence))
                        move_log.append((node.header + "_After", "".join(triplets)))
                    node.sequence = "".join(triplets)
                    node.start, node.end = find_index_pair(node.sequence, "-")

            if not use_cluster_iter:
                candidates_subset.sort(key=lambda x: x.start)

            if use_cluster_iter:
                nt_overlap_groups = [candidates_subset]
            else:
                nt_overlap_groups = disperse_into_overlap_groups(
                    candidates_subset, 0 if self.is_genome else 9
                )

            final_nt_overlap_groups = [(group, "") for group in nt_overlap_groups]

            # AA consensus merge
            AMBIG_PERC = 0.15
            ambig_fails = set()
            for group, tag in final_aa_overlap_groups:
                merge_nodes = list(group)
                if not use_cluster_iter:
                    merge_nodes.sort(key=lambda x: (x.start, x.node))

                new_node, new_header = _build_merge_header(
                    raw_gene, merge_nodes, self.is_genome, self.is_gfm,
                    cluster_index, self.node_to_gff_data, group,
                )

                cand_seq = do_consensus(group, self.threshold)
                non_gap = len(cand_seq) - cand_seq.count("-")
                ambig_percent = cand_seq.count("X") / non_gap if non_gap else 0

                if ambig_percent > AMBIG_PERC:
                    if self.debug == 1:
                        print(f"Gene {raw_gene}: {new_node} failed with {ambig_percent:.2%} ambig percent")
                    # Rejected merge: drop the group -- do not un-merge and pass
                    # the individual sequences through.
                    ambig_fails.add(new_node)
                    continue

                aa_out.append((new_header, cand_seq))
                for node in group:
                    if node.node in module_node_ids:
                        r_start = node.start - cand_seq[:node.start].count("-")
                        r_end = node.end - cand_seq[:node.end].count("-")
                        module_positions.append((cluster_index, node.node, r_start + 1, r_end))
                for n in group:
                    merged_aa_nodes.add(n.node.strip())
                if self.debug > 1:
                    for node in group:
                        aa_out.append((node.node, node.sequence))

            # NT consensus merge
            for group, tag in final_nt_overlap_groups:
                merge_nodes = list(group)
                if not use_cluster_iter:
                    merge_nodes.sort(key=lambda x: (x.start, x.node))

                new_node, new_header = _build_merge_header(
                    raw_gene, merge_nodes, self.is_genome, self.is_gfm,
                    cluster_index, self.node_to_gff_data, group,
                )

                if new_node in ambig_fails:
                    # Merge rejected on the AA side: drop the group here too.
                    continue

                min_start = min(n.start for n in group)
                msa_end = len(group[0].sequence)
                node_max_end = max(n.end for n in group)
                counts_by_col, totals = build_weighted_columns(group, min_start, node_max_end)

                out_seq = []
                for column_counts, total in zip(counts_by_col, totals):
                    if total == 0 or column_counts.get("-", 0) / total > 0.5:
                        out_seq.append("-")
                        continue

                    filtered_keys = []
                    filtered_total = 0
                    most_common_nt = None
                    most_common_count = 0
                    most_common_rank = 0

                    for nt, count in column_counts.items():
                        if nt == "-":
                            continue
                        if nt not in NT_ALLOWED:
                            seq_headers = [n.header for n in group]
                            raise ValueError(
                                f"Unexpected nucleotide '{nt}' in NT consensus merge.\n"
                                f"  Gene: {raw_gene} ({nt_gene})\n"
                                f"  Sequences in group:\n"
                                + "\n".join(f"    {h}" for h in seq_headers)
                            )
                        if count and count / total >= 0.1:
                            filtered_keys.append(nt)
                            filtered_total += count
                            rank = NT_ORDER_INDEX[nt]
                            if count > most_common_count or (
                                count == most_common_count and rank < most_common_rank
                            ):
                                most_common_nt = nt
                                most_common_count = count
                                most_common_rank = rank

                    if not filtered_keys:
                        out_seq.append("-")
                    elif most_common_count / filtered_total > self.threshold:
                        out_seq.append(most_common_nt)
                    elif len(filtered_keys) == 1:
                        out_seq.append(filtered_keys[0])
                    else:
                        out_seq.append(get_IUPAC(filtered_keys))

                new_seq = ("-" * min_start) + "".join(out_seq)
                new_seq += "-" * (msa_end - len(new_seq))
                if self.raw_reads is not None:
                    new_seq, drop_codons, changes = fix_row_ends(new_seq, group, self.raw_reads)
                    recode = {cd for a, cd, _ in changes if a == "edge change"} - drop_codons
                    if drop_codons or recode:
                        ai = next((k for k, (h, _) in enumerate(aa_out) if h == new_header), None)
                        if ai is not None and len(aa_out[ai][1]) * 3 == len(new_seq):
                            aa_row = list(aa_out[ai][1])
                            for cd in drop_codons:
                                aa_row[cd] = "-"
                            for cd in recode:  # a replaced base can change the residue
                                codon = new_seq[3 * cd:3 * cd + 3]
                                if all(b in "ACGT" for b in codon):
                                    aa_row[cd] = translate(codon)
                            aa_out[ai] = (new_header, "".join(aa_row))
                        else:
                            changes.append(("aa row not found", -1, ""))
                    rowend_log.extend((raw_gene, new_header, a, cd, b) for a, cd, b in changes)
                nt_out.append((new_header, new_seq))

        if nt_out:
            write_fasta(path.join(self.nt_gene_output, nt_gene), nt_out, self.compress)
            write_fasta(path.join(self.aa_gene_output, aa_gene), aa_out, self.compress)
        if exact_out and self.exact_output:
            base = aa_gene.removesuffix(".gz").split(".aa.fa")[0]
            write_fasta(path.join(self.exact_output, f"{base}.pep.fa"), [(h, p) for h, p, _ in exact_out], self.compress)
            write_fasta(path.join(self.exact_output, f"{base}.cds.fa"), [(h, c) for h, _, c in exact_out], self.compress)

        return raw_gene, move_log, cluster_coords, this_cluster_csv, merged_aa_nodes, module_positions, rowend_log


def do_folder(input_folder, args):
    """Run the merge pipeline on a single input folder."""
    alternative_gene_finding_mode = args.gene_finding_mode != "normal"
    print("Processing:", input_folder)

    orthoset_root = run_root(input_folder, args.orthoset)
    iter_num = path.basename(orthoset_root).removeprefix("iteration")

    p_path = None
    for p_folder in [
        "clusters", "exonfill",
        "resolve", "blosum",
    ]:
        candidate = path.join(orthoset_root, "outlier", p_folder)
        if path.exists(candidate):
            p_path = candidate
            break

    if p_path is None:
        logerr(f"Outlier output not found under {path.join(orthoset_root, 'outlier')}. Please make sure Outlier has run for this taxa.")
        return False

    ensure_available(p_path)
    aa_gene_input = path.join(p_path, "aa")
    nt_gene_input = path.join(p_path, "nt")

    is_genome = is_genome_by_flag(input_folder)

    if not path.exists(aa_gene_input) or not path.exists(nt_gene_input):
        logerr(f"Merge input (aa/nt) not found at {aa_gene_input}. Please make sure the previous stage has run for this taxa.")
        return False

    aa_gene_output = path.join(orthoset_root, "merge", "aa")
    nt_gene_output = path.join(orthoset_root, "merge", "nt")
    merge_root = path.join(orthoset_root, "merge")
    if path.exists(merge_root):
        rmtree(merge_root)
    for d in (aa_gene_output, nt_gene_output):
        makedirs(d)
    # exonfill's own isoforms (exonfill_place.write_rows), and where each one's exons lie
    # the clusters stage only drops exonfill's records and rows, so its rows still stand
    rows_dir = (path.join(orthoset_root, "outlier", "exonfill", "rows")
                if is_genome and path.basename(path.dirname(aa_gene_input)) in ("clusters", "exonfill") else None)
    if rows_dir:
        # outlier seals exonfill once cluster_consensus has read it; the rows table reads its aa/ and nt/
        ensure_available(path.join(orthoset_root, "outlier", "exonfill"))
    # read in place, loose or sealed by the exonfill stage (checkpoint.pack_flat)
    rows = _open_rows(rows_dir) if rows_dir and path.isdir(rows_dir) else None
    exact_output = path.join(merge_root, "exact") if rows else None
    if exact_output:
        makedirs(exact_output)
    row_spans = _row_spans(rows) if rows else {}

    expected_gff_path = path.join(orthoset_root, "coords", args.orthoset + "_coords.gff")
    for tag in ("column_cull", "flexcull"):
        trimmed_gff = path.join(orthoset_root, "coords", f"{args.orthoset}_{tag}_coords.gff")
        if path.exists(trimmed_gff):
            expected_gff_path = trimmed_gff
    for gff_candidate in [
        path.join(orthoset_root, "outlier", "exonfill", f"{args.orthoset}_exonfill_coords.gff"),
        path.join(orthoset_root, "outlier", "resolve", f"{args.orthoset}_resolve_coords.gff"),
    ]:
        if path.exists(gff_candidate):
            expected_gff_path = gff_candidate
            break

    gff_data = {}
    gff_parents = {}
    gff_result = defaultdict(list)
    node_to_gff_data = {}

    if is_genome:
        with open(expected_gff_path) as fp:
            for line in fp:
                fields = line.strip().split("\t")
                if line.startswith("#"):
                    if line.startswith("##sequence-region"):
                        seqid, region = sequence_region(line)
                        gff_parents[seqid] = region + "\n"
                    continue
                if len(fields) < 9:
                    continue

                attributes = fields[8]
                strand = fields[6]
                name = attributes.split("Name=")[1].split(";")[0]
                gene = attributes.split("Parent=")[1].split(";")[0]
                parent = fields[0]
                start = fields[3]
                end = fields[4]

                node_to_gff_data[name] = parent, int(start), int(end), strand
                gff_data[name] = parent, int(start), int(end), strand
                gff_result[parent].append((int(start), line.strip()))

    # Cluster metadata + pseudogene/multi-exon annotation are GENOME-ONLY and
    # feed the cluster_iter CSV. Gate on the cluster CSV's existence, NOT
    # is_genome: the genome flag lives with the once-built sequences DB and isn't
    # reliably visible from a later iteration's merge input, so is_genome can read
    # False on a genuine genome run and wrongly drop the pseudogene/cassette tags.
    # The cluster CSV is produced by the genome outlier path every iteration and
    # never by reads, so it is the correct gate here.
    resolve_clusters = defaultdict(list)
    kept_under_floor = frozenset()
    resolve_header = []
    multi_exon_col = None
    pass2_group_col = None
    contained_in_col = None
    splice_flags_col = None
    resolve_csv_path = path.join(orthoset_root, "outlier", "clusters", "cluster_clusters.csv")
    if not path.exists(resolve_csv_path):
        resolve_csv_path = path.join(orthoset_root, "outlier", "exonfill", "exonfill_clusters.csv")
    if not path.exists(resolve_csv_path):
        resolve_csv_path = path.join(orthoset_root, "outlier", "resolve", "resolve_clusters.csv")
    if path.exists(resolve_csv_path):
        # Pseudogene tagging + multi-exon labelling: annotate the cluster rows
        # in memory -- no on-disk clone. Read the recovery step's cluster CSV
        # once, thread the row dicts through pseudogene
        # tagging then multi-exon labelling, reading its gff + aa as
        # read-only inputs; merge never writes into that folder. Modules
        # resolve columns by name, so the source may be its cluster CSV or
        # the row-filtered cluster_clusters.csv. The mxm debug log lands in merge.
        from .outlier import mxm_label, pseudogene_detect
        from .outlier.exonfill_place import _is_recovered_token
        _exon_dir = path.join(orthoset_root, "outlier", "exonfill")
        _exon_gff = path.join(_exon_dir, f"{args.orthoset}_exonfill_coords.gff")
        _exon_aa = path.join(_exon_dir, "aa")
        with open(resolve_csv_path, newline="") as csv_fp:
            _dr = DictReader(csv_fp)
            resolve_header = list(_dr.fieldnames)
            _rows = list(_dr)
        _nodes_in = {n.strip() for row in _rows for n in row["nodes_in_cluster"].split("; ")}
        _labelled = _label_unlabelled_bases(_rows)
        if _labelled:
            logv(f"Labelled {len(_labelled)} untyped root rows BASE for their alternatives", level=1)
        _rows, resolve_header = pseudogene_detect.run(
            gff_path=_exon_gff, csv_path=resolve_csv_path, aa_dir=_exon_aa,
            verbose=getattr(args, "verbose", 1),
            rows=_rows, fieldnames=resolve_header,
            genome_dir=input_folder if is_genome else None,
            threads=args.processes,
        )
        _promoted = _promote_failed_bases(_rows, args.cluster_min_coverage, gff_data)
        for gene, old, new, retyped in _promoted:
            logv(f"{gene}: base {old} under the coverage floor; {new} promoted, "
                 f"siblings retyped {retyped}", level=2)
        if _promoted:
            logv(f"Promoted {len(_promoted)} alternatives whose base fell under the coverage floor", level=1)
        kept_under_floor = frozenset(_keep_under_floor(_rows, args.cluster_min_coverage))
        if kept_under_floor:
            logv(f"Kept {len(kept_under_floor)} rows under the coverage floor beside a passing row, tagged", level=1)
        _rows, resolve_header = mxm_label.run(
            gff_path=_exon_gff, csv_path=resolve_csv_path, aa_dir=_exon_aa,
            log_path=path.join(orthoset_root, "merge", "mxm_label_debug.log"),
            verbose=getattr(args, "verbose", 1),
            rows=_rows, fieldnames=resolve_header,
        )
        # pseudogene_detect drops dead-end isoforms outright. Recoveries only they
        # used go with them, not left behind as exons and unclustered fragments.
        _nodes_out = {n.strip() for row in _rows for n in row["nodes_in_cluster"].split("; ")}
        _orphans = {n for n in _nodes_in - _nodes_out if _is_recovered_token(n)}
        if _orphans:
            for node in _orphans:
                gff_data.pop(node, None)
            for parent, lines in gff_result.items():
                gff_result[parent] = [
                    (start, line) for start, line in lines
                    if line.split("Name=")[1].split(";")[0] not in _orphans
                ]
        for row in _rows:
            node_set = [n.strip() for n in row["nodes_in_cluster"].split("; ") if n.strip()]
            pseudo_tag = row["pseudogenic"].strip()
            # raw_line rebuilt in header order so the downstream positional
            # as_fields split lines up with the header-derived column indices.
            raw_line = ",".join(row[f] for f in resolve_header)
            resolve_clusters[row["gene"]].append(
                (row["cluster_index"], float(row["cluster_coverage"]),
                 node_set, pseudo_tag, raw_line)
            )
        # multi_exon (exonfill input, trails at [9]) and pass2_group
        # (directional/resolve input, at [8]) sit at input-specific indices --
        # resolve by header name, never by fixed position, or one reads as other.
        multi_exon_col = resolve_header.index("multi_exon") if "multi_exon" in resolve_header else None
        pass2_group_col = resolve_header.index("pass2_group") if "pass2_group" in resolve_header else None
        contained_in_col = resolve_header.index("contained_in") if "contained_in" in resolve_header else None
        splice_flags_col = resolve_header.index("splice_flags") if "splice_flags" in resolve_header else None

    raw_reads = None
    if not is_genome and not alternative_gene_finding_mode and not getattr(args, "no_rowend_fix", False):
        # the row-end fix reads each row's reads whole: fetch every merge-input read once, before the workers fork
        ids = set()
        nt_files = [path.join(nt_gene_input, f) for f in listdir(nt_gene_input)]
        if args.processes > 1:
            with get_context("fork").Pool(args.processes) as pool:
                for part in pool.imap_unordered(_file_read_ids, nt_files, chunksize=8):
                    ids.update(part)
        else:
            for nt_file in nt_files:
                ids.update(_file_read_ids(nt_file))
        raw_reads = fetch_reads(input_folder, ids, args.processes)
        logv(f"Row-end fix: {len(raw_reads)} of {len(ids)} merge-input reads fetched", level=2)

    consensus_merge = ConsensusMerge(
        aa_gene_input, nt_gene_input, aa_gene_output, nt_gene_output,
        is_genome, alternative_gene_finding_mode, args.compress, args.debug,
        args.consensus_threshold, args.cluster_min_coverage,
        node_to_gff_data, resolve_clusters, rows, exact_output,
        kept_under_floor, raw_reads,
    )

    logs = []
    if args.processes > 1:
        # Forked after the jobs exist, so workers inherit them and the dispatch
        # carries only an index. imap returns in listdir order, matching the
        # single-process branch; the manager queue this replaces returned results
        # in completion order.
        global _MERGE_JOBS, _MERGE
        _MERGE_JOBS = [(g, make_nt_name(g)) for g in listdir(aa_gene_input)]
        _MERGE = consensus_merge
        try:
            with get_context("fork").Pool(args.processes) as pool:
                logs = list(
                    pool.imap(_merge_job, range(len(_MERGE_JOBS)), chunksize=1)
                )
        finally:
            _MERGE_JOBS = None
            _MERGE = None
    else:
        for aa_gene in listdir(aa_gene_input):
            logs.append(consensus_merge.do_gene(
                aa_gene, make_nt_name(aa_gene),
            ))

    taxa = path.basename(input_folder)
    gene_to_cluster_coords = defaultdict(list)
    log_distances = []
    this_cluster_csv = []
    log_output = []
    gene_to_merged_aa_nodes = defaultdict(set)
    module_by_row = defaultdict(list)

    rowend_rows = []
    for gene, log, clusters, cluster_csv, merged_aa_nodes, module_positions, rowend in logs:
        rowend_rows.extend(rowend)
        gene_to_cluster_coords[gene].extend(clusters)
        for ci, c_node, c_start, c_end in module_positions:
            module_by_row[(gene, ci)].append(f"{c_node}:{c_start}-{c_end}")
        if merged_aa_nodes:
            gene_to_merged_aa_nodes[gene].update(merged_aa_nodes)
        if cluster_csv:
            this_cluster_csv.extend(cluster_csv)
        if args.debug and log:
            log_output.extend(log)

    if raw_reads is not None:
        with open(path.join(orthoset_root, "merge", "rowend_changes.csv"), "w") as fh:
            fh.write("gene,row,action,codon,bases\n")
            fh.writelines(f"{g},{h},{a},{cd},{b}\n" for g, h, a, cd, b in rowend_rows)
        logv(f"Row-end fix: {len(rowend_rows)} changes "
             f"({sum(r[2] == 'codon removed' for r in rowend_rows)} codons removed, "
             f"{sum(r[2] == 'cut to N' for r in rowend_rows)} cut to N, {sum(r[2] == 'mask' for r in rowend_rows)} masked, "
             f"{sum(r[2] == 'edge mask' for r in rowend_rows)} read-edge masked, "
             f"{sum(r[2] == 'edge change' for r in rowend_rows)} read-edge replaced)", level=1)

    # In normal mode, do_gene doesn't iterate resolve_clusters, so the cluster CSV is empty.
    # Synthesize it from the loaded resolve_clusters so gene/pseudogene features still get emitted.
    if not this_cluster_csv and resolve_clusters:
        for gene_entries in resolve_clusters.values():
            for _idx, _cov, _nodes, _pseudo, raw_line in gene_entries:
                this_cluster_csv.append(raw_line)

    csv_log_output = path.join(orthoset_root, "merge", f"{args.orthoset}_cluster_iter{iter_num}.csv")
    all_clustered_nodes = set()
    if this_cluster_csv:
        group_exon_counts = defaultdict(set)
        group_sizes = defaultdict(int)
        for line in this_cluster_csv:
            as_fields = line.split(",")
            # Repeat and truncated copies (pseudogene_detect, pseudogenic column)
            # must not count toward their cluster's asymmetric determination.
            if len(as_fields) > 6 and as_fields[6].strip().lower() in ("repeat_copy", "truncated"):
                continue
            try:
                cov = float(as_fields[3])
            except (ValueError, TypeError, IndexError):
                cov = 0.0
            if cov < args.cluster_min_coverage:
                continue
            gene = as_fields[0].split(".")[0]
            base = as_fields[1].split("_", 1)[0]
            exon_count = len([n for n in as_fields[5].split("; ") if n.strip()])
            key = (gene, base)
            group_exon_counts[key].add(exon_count)
            group_sizes[key] += 1
        asymmetric_groups = {
            key
            for key, counts in group_exon_counts.items()
            if group_sizes[key] > 1 and len(counts) > 1
        }

        # newline="\r\n" forces CRLF on every '\n' written below, matching the
        # csv.DictWriter output of the cluster CSV (RFC-4180). Without it this
        # file lands LF-only on Linux and CSV editors don't engage grid mode.
        # frame notes for untagged rows that read with stops, from their final GFF spans (pseudogene_detect.frame_note)
        from .outlier import pseudogene_detect as _pd
        _frame_genome = None
        if is_genome:
            try:
                from .outlier.exonfill_stage import DbGenome as _DbGenome
                _frame_genome = _DbGenome(input_folder)
            except Exception:
                _frame_genome = None
        _frame_chains = _pd.exon_chains(path.join(orthoset_root, "outlier", "exonfill", "work")) if _frame_genome else {}
        # each node's first alignment column in exonfill's MSA (merge orders a row's exons by it), per gene, read once when first needed
        _msa_cols = {}
        def _node_cols(family):
            if family not in _msa_cols:
                _f = _pd._find_msa_file(path.join(orthoset_root, "outlier", "exonfill", "aa"), family)
                _ns = _pd.parse_msa_nodes(_f)[0] if _f else {}
                _msa_cols[family] = {n: min(v[1]) for n, v in _ns.items() if v[1]}
            return _msa_cols[family]
        # each node's hit frame: nt from its GFF span's 5' end to its first codon (as pseudogene_detect._gff_offsets)
        _node_off = {}
        if _frame_genome is not None:
            _seqlen = {}
            with open(expected_gff_path) as _fp:
                for _line in _fp:
                    if _line.startswith("##sequence-region"):
                        _q = _line.split()
                        if len(_q) == 4:
                            _seqlen[_q[1]] = int(_q[3])
                        continue
                    _q = _line.rstrip("\n").split("\t")
                    if len(_q) < 9 or _q[2] != "exon" or "Name=" not in _q[8]:
                        continue
                    # the hit frame is Note's first field: reporter writes Note=<frame>[,Chromosome|,Mitochondrial|,Plasmid]
                    _m = re.search(r"Note=(-?\d)(?:[;,]|$)", _q[8]) or re.search(r"frame=(-?\d)", _q[8])
                    if not _m:
                        continue
                    _fr, _a, _b = abs(int(_m.group(1))), int(_q[3]), int(_q[4])
                    if _q[1] in ("ExonFinder", "FlankScan"):
                        _off = _fr - 1
                    elif _q[6] == "+":
                        _off = (_fr - _a) % 3
                    elif _q[0] in _seqlen:
                        _off = (_fr - (_seqlen[_q[0]] - _b + 1)) % 3
                    else:
                        continue
                    _node_off[_q[8].split("Name=")[1].split(";")[0]] = (_a, _b, _q[6], _off)
        # each alternative typed by its outermost difference from its BASE in genome order, with the start block it
        # begins on and the records it varies inside that block, on the rows as they now stand
        shapes, by_locus = {}, defaultdict(list)
        for line in this_cluster_csv:
            f = line.split(",")
            if len(f) > 7:
                by_locus[(f[0].split(".")[0], f[1].split("_", 1)[0])].append(
                    (f[1], [n.strip() for n in f[5].split("; ") if n.strip()], f[7].strip()))

        def _place(n):
            g = gff_data.get(n) or gff_data.get(n.replace("&&", "%26%26"))
            return None if g is None else (g[0], g[1], g[3])
        for (g_name, b_idx), rows in by_locus.items():
            b_row = [r for r in rows if r[0] == b_idx]
            alts = [r for r in rows if r[0] != b_idx and r[2] in ("IMX", "N-terminal", "C-terminal")]
            if b_row and alts:
                for k, v in isoform_shape(b_row[:1] + alts, _place).items():
                    shapes[(g_name, k)] = v
        with open(csv_log_output, "w", newline="\r\n") as csv_fp:
            csv_fp.write(
                "gene,cluster_index,total_nodes_in_cluster,cluster_coverage,"
                "ambiguous_fraction,nodes_in_cluster,sequence,cluster_gff_start,cluster_gff_end,pseudogenic,isoform_type,Asymmetric,module_aa_positions,multi_exon,pass2_group,contained_in,splice_flags,start_block,nested_imx\n"
            )
            for line in this_cluster_csv:
                as_fields = line.split(",")
                try:
                    cov = float(as_fields[3])
                except (ValueError, TypeError, IndexError):
                    cov = 0.0
                if cov < args.cluster_min_coverage and (as_fields[0], as_fields[1]) not in kept_under_floor:
                    continue

                nodes = [n.strip() for n in as_fields[5].split("; ") if n.strip()]
                gene = as_fields[0].split(".")[0]
                cluster_index = as_fields[1]
                module_field = "; ".join(module_by_row.get((gene, cluster_index), []))
                cluster_name = f"{gene}_clus_{cluster_index}"

                isoform_type = as_fields[7].strip() if len(as_fields) > 7 else ""
                isoform_type, start_block, nested_imx = shapes.get((gene, cluster_index), (isoform_type, "", ""))
                pseudo_tag = as_fields[6].strip() if len(as_fields) > 6 else ""
                # Resolve both by header-derived index (set above): blank when
                # the input type doesn't carry that column.
                pass2_group = (as_fields[pass2_group_col].strip()
                               if pass2_group_col is not None and len(as_fields) > pass2_group_col
                               else "")
                multi_exon = (as_fields[multi_exon_col].strip()
                              if multi_exon_col is not None and len(as_fields) > multi_exon_col
                              else "")
                contained_in = (as_fields[contained_in_col].strip()
                                if contained_in_col is not None and len(as_fields) > contained_in_col
                                else "")
                # Always written, so combine's per-taxa concatenation keeps one
                # column layout.
                splice_flags = (as_fields[splice_flags_col].strip()
                                if splice_flags_col is not None and len(as_fields) > splice_flags_col
                                else "")
                base_line = ",".join(as_fields[:6])
                asymmetric = (
                    "True"
                    if (gene, cluster_index.split("_", 1)[0]) in asymmetric_groups
                    else ""
                )

                all_clustered_nodes.update(nodes)

                if not any(n in gene_to_merged_aa_nodes.get(gene, set()) for n in nodes):
                    lowest_start = highest_end = None
                    this_parent = None
                    for node in nodes:
                        gff_parent, gff_start, gff_end, _ = gff_data[node]
                        gff_start, gff_end = row_spans.get((gene, cluster_index, node), (gff_start, gff_end))
                        this_parent = this_parent or gff_parent
                        lowest_start = gff_start if lowest_start is None else min(lowest_start, gff_start)
                        highest_end = gff_end if highest_end is None else max(highest_end, gff_end)
                    csv_fp.write(f"{base_line},{this_parent},{lowest_start},{highest_end},{pseudo_tag},{isoform_type},{asymmetric},{module_field},{multi_exon},{pass2_group},{contained_in},{splice_flags},{start_block},{nested_imx}\n")
                    continue

                lowest_start = highest_end = None
                this_parent = None
                feature_type = "pseudogene" if pseudo_tag else "gene"

                # Push the pseudogenic tag as the GFF Note; escape GFF-reserved
                # chars so a flag string like "stops:3" stays one attribute value.
                _note = pseudo_tag.replace(";", "%3B").replace(",", "%2C").replace("=", "%3D")
                note_attr = f"Note={_note};" if pseudo_tag else ""

                _trims = {}
                if _frame_genome is not None and not pseudo_tag:
                    _spans, _frames, _cols = [], {}, {}
                    _nc = _node_cols(gene)
                    for node in nodes:
                        _p, _s, _e, _st = gff_data[node]
                        _s, _e = row_spans.get((gene, cluster_index, node), (_s, _e))
                        _spans.append((_p, _st, _s, _e))
                        if node in _nc:
                            _cols[(_s, _e)] = _nc[node]
                        _o = _node_off.get(node)
                        if _o is not None:
                            # the frame moves with the span's 5' end
                            _d = (_s - _o[0]) if _st == "+" else (_o[1] - _e)
                            _frames[(_s, _e)] = (_o[3] - _d) % 3
                    _note = _pd.frame_note(_spans, _frame_chains.get(f"{gene}#{cluster_index}", []), _frame_genome, _trims, _frames, _cols)
                    if _note:
                        splice_flags = " | ".join(x for x in (splice_flags, _note) if x)
                _cds_parts = {}
                for node in nodes:
                    gff_parent, gff_start, gff_end, gff_frame = gff_data[node]
                    gff_start, gff_end = row_spans.get((gene, cluster_index, node), (gff_start, gff_end))
                    # segment lines keep the splice-site borders; the codon trim at frame breaks goes in CDS lines
                    if _trims:
                        _cds_parts[(gff_start, gff_end)] = (gff_parent, gff_frame)
                    gff_result[gff_parent].append((
                        gff_start,
                        f"{gff_parent}\tSapphyre\t{feature_type}\t{gff_start}\t{gff_end}\t.\t{gff_frame}\t.\tID={cluster_name};Name={cluster_name};{note_attr}",
                    ))
                    this_parent = this_parent or gff_parent
                    lowest_start = gff_start if lowest_start is None else min(lowest_start, gff_start)
                    highest_end = gff_end if highest_end is None else max(highest_end, gff_end)
                if _cds_parts:
                    # one CDS line per segment of the row, trimmed where frame_note trimmed it; phase from the first exon's hit frame and the
                    # cumulative trimmed length (the trimmed exons read in one frame, as merge's protein does)
                    _plus = next(iter(_cds_parts.values()))[1] == "+"
                    _order = sorted(_cds_parts, key=lambda x: x[0], reverse=not _plus)
                    _k0 = _frames.get(_order[0], 0) or 0
                    _done = 0
                    for _seg in _order:
                        _par, _str = _cds_parts[_seg]
                        _a, _b = _trims.get(_seg, _seg)
                        _phase = _k0 if _done == 0 else (3 - ((_done - _k0) % 3)) % 3
                        gff_result[_par].append((
                            _a,
                            f"{_par}\tSapphyre\tCDS\t{_a}\t{_b}\t.\t{_str}\t{_phase}\tParent={cluster_name};",
                        ))
                        _done += _b - _a + 1

                csv_fp.write(f"{base_line},{this_parent},{lowest_start},{highest_end},{pseudo_tag},{isoform_type},{asymmetric},{module_field},{multi_exon},{pass2_group},{contained_in},{splice_flags},{start_block},{nested_imx}\n")

    # Emit unclustered nodes as pseudogenic_exon fragments
    if gff_data and resolve_clusters:
        # gff_data is in GFF file order, so fragments that share a start keep a fixed order
        unclustered_nodes = [n for n in gff_data if n not in all_clustered_nodes]
        for node_name in unclustered_nodes:
            gff_parent, gff_start, gff_end, gff_frame = gff_data[node_name]
            fragment_id = f"fragment_{node_name}"
            gff_result[gff_parent].append((
                gff_start,
                f"{gff_parent}\tSapphyre\tpseudogenic_exon\t{gff_start}\t{gff_end}\t.\t{gff_frame}\t.\tID={fragment_id};Name={fragment_id};Note=unclustered_gene_fragment;",
            ))

    if gff_result:
        new_gff_output = path.join(orthoset_root, "merge", f"{args.orthoset}_coords_iter{iter_num}.gff")
        with open(new_gff_output, "w") as gff_fp:
            gff_fp.write("##gff-version 3\n")
            for parent, lines in gff_result.items():
                gff_fp.write(gff_parents[parent])
                lines.sort(key=lambda x: x[0])
                gff_fp.write("\n".join(i[1] for i in lines) + "\n")

    if args.cluster_log_output is not None:
        for gene_a, gene_b in combinations(gene_to_cluster_coords.keys(), 2):
            for cluster_a in gene_to_cluster_coords[gene_a]:
                for cluster_b in gene_to_cluster_coords[gene_b]:
                    overlap = get_overlap(cluster_a[0], cluster_a[1], cluster_b[0], cluster_b[1], 1)
                    if overlap is None:
                        continue
                    overlap_amount = overlap[1] - overlap[0]
                    log_distances.append((
                        f"{taxa},{gene_a},{cluster_a[0]}-{cluster_a[1]},{gene_b},{cluster_b[0]}-{cluster_b[1]},{overlap_amount}\n",
                        overlap_amount,
                    ))

        if not path.exists(args.cluster_log_output):
            with open(args.cluster_log_output, "w") as f:
                f.write("Taxa,GeneA,RegionA,GeneB,RegionB,Overlap\n")

        with open(args.cluster_log_output, "a") as f:
            if log_distances:
                log_distances.sort(key=lambda x: x[1], reverse=True)
                for log_line, _ in log_distances:
                    f.write(log_line)

    seal(p_path, args.archive_checkpoints)
    seal(path.join(orthoset_root, "outlier", "exonfill"), args.archive_checkpoints)

    # Terminal stage: no consumer to seal it.
    seal(merge_root, args.archive_checkpoints)
    return True


def main(args):
    """Entry point for consensus merge."""
    inputs = expand_input_taxa(args.INPUT)
    if not all(path.exists(i) for i in inputs):
        logv("ERROR: All folders passed as argument must exists.", level=0)
        return False
    failed = 0
    for folder in inputs:
        reset_elapsed()  # taxa boundary
        set_taxa_log(folder, args)
        if not do_folder(folder, args):
            failed += 1
    log_step("", "overall.", module=True, level=0)
    return stage_outcome(len(inputs), failed)


if __name__ == "__main__":
    raise RuntimeError("Cannot be called directly, please use the module:\nsapphyre MergeOverlap")
