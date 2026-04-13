"""Exon recovery via PSSM-to-genome DP alignment.

Thin Python wrapper around the Rust exon_dp binary. All heavy lifting
(RocksDB genome loading, GFF/cluster parsing, FASTA reading, PSSM-DP
alignment) happens in Rust. Python handles only:
  - Calling the Rust binary via subprocess
  - Post-processing with hmm_align / column_cull / codon_map_nt
  - Writing output files (FASTA, GFF, CSV, logs)
"""
from __future__ import annotations

from multiprocessing import Pool
from time import time
import traceback
from collections import defaultdict
from os import listdir, makedirs, path
from pathlib import Path
from shutil import copy, rmtree
from typing import Dict, List, NamedTuple, Optional, Set, Tuple

from sapphyre_tools import exon_dp

from ..aligner import codon_map_nt, hmm_align
from ..utils import column_cull
from ..utils.common import is_genome_by_flag
from ..utils.core import get_temp_dir, printv
from ..utils.parsers import parse_fasta, write_fasta
from ..utils.timekeeper import KeeperMode, TimeKeeper
from . import pseudogene_detect


class GeneJob(NamedTuple):
    aa_file: str
    input_aa_path: str
    input_nt_path: str
    out_aa_path: str
    out_nt_path: str
    recovered: Optional[List[Tuple]]
    motif_hits: Optional[List[Tuple]]
    compress: str
    table: int
    verbose: int
    debug_level: int
    log_dir: Optional[str]


# Module-level globals set by init_pool_worker for multiprocessing Pool
pool_gff_nodes: Dict[str, Tuple[str, int, int, str]] = {}
pool_tmpdir: str = ""


def init_pool_worker(gff_nodes, tmpdir):
    global pool_gff_nodes, pool_tmpdir
    pool_gff_nodes = gff_nodes
    pool_tmpdir = tmpdir


def genomic_sort_key(record, gff_nodes):
    header = record[0]
    fields = header.split("|")
    node_field = fields[3] if len(fields) > 3 else ""
    node_name = node_field.replace("NODE_", "")
    gff_entry = gff_nodes.get(node_name)
    if gff_entry:
        parent, start, end, _ = gff_entry
    else:
        parent = ""
        start = end = 0
    primary = node_name.split("&&")[0].split("_")[0]
    try:
        node_int = int(primary)
    except (ValueError, TypeError):
        node_int = 0
    return (parent, start, end, node_int, node_field)


def parse_fasta_str(filepath):
    """Wrap parse_fasta, normalising any int headers to str."""
    for header, seq in parse_fasta(filepath):
        yield (str(header) if isinstance(header, int) else header), seq


def post_process_gene(job: GeneJob) -> Tuple[Set[str], Set[str]]:
    """Process a single gene: hmm_align, column_cull, codon_map_nt.

    Returns (kicked_headers, kicked_nodes) for this gene.
    """
    gff_nodes = pool_gff_nodes
    tmpdir = pool_tmpdir

    aa_file = job.aa_file
    nt_file = aa_file.replace(".aa.", ".nt.").replace("aa.fa", "nt.fa")
    src_aa = path.join(job.input_aa_path, aa_file)
    dst_aa = path.join(job.out_aa_path, aa_file)
    src_nt = path.join(job.input_nt_path, nt_file)
    dst_nt = path.join(job.out_nt_path, nt_file)

    # No recovered exons or motif hits — just copy
    if job.recovered is None and job.motif_hits is None:
        copy(src_aa, dst_aa)
        if path.exists(src_nt):
            copy(src_nt, dst_nt)
        return set(), set()

    recovered = job.recovered or []
    motif_hits = job.motif_hits or []

    try:
        existing = list(parse_fasta_str(src_aa))
    except (ValueError, OSError):
        print(f"[exonfinder] Failed to parse fasta '{src_aa}': {traceback.format_exc()}")
        return set(), set()

    refs_aa = []
    cands_aa = []
    for header, seq in existing:
        if header.endswith("."):
            refs_aa.append((header, seq))
        else:
            cands_aa.append((header, seq.replace("-", "").replace(".", "")))

    for _gene, exon_header, aa_seq, nt_seq, _region, _score, _ckey, _na, _nb in recovered:
        cands_aa.append((exon_header, aa_seq))

    for motif_header, motif_aa, motif_nt in motif_hits:
        cands_aa.append((motif_header, motif_aa))

    aligned = list(hmm_align.align(cands_aa, refs_aa, tmpdir))

    cull_nt_seqs = {}
    if path.exists(src_nt):
        try:
            for header, seq in parse_fasta_str(src_nt):
                cull_nt_seqs[header] = seq.replace("-", "").replace(".", "")
        except (ValueError, OSError):
            print(f"[exonfinder] Failed to parse NT fasta '{src_nt}': {traceback.format_exc()}")

    for _gene, exon_header, _aa_seq, nt_seq, _region, _score, _ckey, _na, _nb in recovered:
        cull_nt_seqs[exon_header] = nt_seq

    for motif_header, motif_aa, motif_nt in motif_hits:
        cull_nt_seqs[motif_header] = motif_nt

    culled_records, nt_cull_map, _gff_cull_map, _gff_intron_map, _exon_split_map = (
        column_cull.cull_columns(
            aligned,
            nt_seqs=cull_nt_seqs,
            debug=job.debug_level,
            log_dir=job.log_dir,
        )
    )

    kicked_headers: Set[str] = set()
    kicked_nodes: Set[str] = set()

    culled_header_set = {h for h, _ in culled_records}
    for rec in recovered:
        if rec[1] not in culled_header_set:
            kicked_headers.add(rec[1])

    for header, _seq in existing:
        if not header.endswith(".") and header not in culled_header_set:
            fields = header.split("|")
            node_field = fields[3] if len(fields) > 3 else ""
            node_name = node_field.replace("NODE_", "")
            if node_name:
                kicked_nodes.add(node_name)

    refs_out = [(h, s.upper()) for h, s in culled_records if h.endswith(".")]
    cands_out = [(h, s.upper()) for h, s in culled_records if not h.endswith(".")]
    cands_out.sort(key=lambda r: genomic_sort_key(r, gff_nodes))
    culled_records = refs_out + cands_out

    write_fasta(dst_aa, culled_records, job.compress)

    if cull_nt_seqs:
        nt_input = []
        for header, _ in culled_records:
            if header.endswith(".") or header not in cull_nt_seqs:
                continue
            nt_seq = cull_nt_seqs[header]
            drops = nt_cull_map.get(header)
            if drops:
                codons = [nt_seq[i:i + 3] for i in range(0, len(nt_seq), 3)]
                for idx in sorted(set(drops), reverse=True):
                    if 0 <= idx < len(codons):
                        codons.pop(idx)
                nt_seq = "".join(codons)
            nt_input.append((header, nt_seq.upper()))
        if nt_input:
            safe_name = aa_file.replace("/", "_").replace("\\", "_")
            tmp_nt = path.join(tmpdir, f"exonfinder_nt_{safe_name}")
            write_fasta(tmp_nt, nt_input, False)
            codon_map_nt.align_nt(
                dst_aa, tmp_nt, dst_nt, job.table, job.verbose, job.compress,
            )

    return kicked_headers, kicked_nodes


def do_folder(folder: str, args, sub_dir: str) -> bool:
    tk = TimeKeeper(KeeperMode.DIRECT)

    is_genome = is_genome_by_flag(folder)
    if not is_genome:
        printv(f"Skipping {folder}: not a genome assembly.", args.verbose)
        return True

    printv(f"ExonFinder processing: {folder}", args.verbose)

    # Resolve input paths
    input_folder = Path(folder, "outlier", sub_dir)
    if not input_folder.exists():
        input_folder = Path(folder, sub_dir)

    input_aa_path = str(input_folder / "aa")

    # Output directory
    output_folder = path.join(folder, "outlier", "exonfinder")
    out_aa_path = path.join(output_folder, "aa")
    out_nt_path = path.join(output_folder, "nt")

    if path.exists(output_folder):
        rmtree(output_folder)
    makedirs(out_aa_path, exist_ok=True)
    makedirs(out_nt_path, exist_ok=True)

    # Find GFF path (needed for post-processing GFF merge)
    resolve_gff_path = None
    for search_dir in [input_folder, Path(folder, "outlier", "resolve")]:
        if search_dir.exists():
            matches = sorted(search_dir.glob("*_coords.gff"))
            if matches:
                resolve_gff_path = str(matches[0])
                break

    # Cluster CSV path (needed for post-processing CSV update)
    cluster_csv_path = str(input_folder / "resolve_clusters.csv")

    # Call Rust via pyo3 — reads RocksDB, GFF, clusters, FASTAs directly
    printv("Running exon_dp...", args.verbose)
    start = time()
    rust_output = exon_dp(folder, sub_dir)
    print(f"Rust took {time()-start:.2f}s")

    gff_nodes: Dict[str, Tuple[str, int, int, str]] = {
        name: (e["scaffold"], e["start"], e["end"], e["strand"])
        for name, e in rust_output["gff_nodes"].items()
    }
    genes = rust_output["genes"]
    genome_count = rust_output["genome_count"]
    all_genes = [i for i in listdir(input_aa_path) if i.endswith(".fa") or ".fa." in i]

    all_log: List[str] = []
    all_gff_lines: List[str] = []
    all_recovered: List[Tuple[str, str, str, str, str, float, str, str, str]] = []
    gene_to_recovered: Dict[str, List[Tuple[str, str, str, str, str, float, str, str, str]]] = defaultdict(list)
    total_gaps = 0
    total_hits = 0

    for gi, result in enumerate(rust_output["results"]):
        gene_name = genes[gi] if gi < len(genes) else "?"
        gaps = result["gaps"]
        hits = result["hits"]
        all_log.extend(result["log"])
        all_gff_lines.extend(result["gff_lines"])
        for rec in result["recovered"]:
            # Guard: trim ≤2 nt overhang vs aa*3 (Rust refine_boundaries fix is canonical).
            nt = rec["nt_seq"]
            exp = sum(1 for c in rec["aa_seq"] if c not in "-.") * 3
            surplus = len(nt) - exp
            if 0 < surplus <= 2:
                nt = nt[:exp]
            elif surplus > 2:
                print(f"[exonfinder] WARNING: NT surplus {surplus}bp for {rec['header']}, not trimmed")
            tup = (
                rec["gene"], rec["header"], rec["aa_seq"], nt,
                rec["region"], rec["score"], rec["cluster_key"],
                rec["node_a_name"], rec["node_b_name"],
            )
            all_recovered.append(tup)
            gene_to_recovered[rec["gene"]].append(tup)
        total_gaps += gaps
        total_hits += hits

    # Process motif scan results
    motif_log: List[str] = rust_output.get("motif_log", [])
    motif_results = rust_output.get("motif_results", [])
    motif_gff_lines: List[str] = rust_output.get("motif_gff_lines", [])
    all_gff_lines.extend(motif_gff_lines)
    gene_to_motif: Dict[str, List[Tuple[str, str, str]]] = defaultdict(list)
    motif_total_hits = 0
    for mr in motif_results:
        gene = mr["gene"]
        for hit in mr["hits"]:
            # Strip gap padding from aa/nt for post-processing
            aa_clean = hit["aa_seq"].replace("-", "")
            nt_clean = hit["nt_seq"].replace("-", "")
            gene_to_motif[gene].append((hit["header"], aa_clean, nt_clean))
            motif_total_hits += 1

    # Register recovered DP nodes in gff_nodes for genomic sort
    for _gene, exon_header, _aa, _nt, region_str, _score, _ckey, _na, _nb in all_recovered:
        dp_name = exon_header.split("|")[3].replace("NODE_", "")
        try:
            colon = region_str.index(":")
            paren = region_str.index("(")
        except ValueError:
            print(f"[exonfinder] Malformed region_str '{region_str}' for {exon_header}, skipping GFF registration")
            continue
        scaffold = region_str[:colon]
        coords = region_str[colon + 1:paren]
        strand = region_str[paren + 1:paren + 2]
        r_start, r_end = coords.split("-")
        gff_nodes[dp_name] = (scaffold, int(r_start), int(r_end), strand)

    # Register motif scan nodes in gff_nodes for genomic sort
    for mr in motif_results:
        for hit in mr["hits"]:
            motif_node = hit["header"].split("|")[3].replace("NODE_", "") if len(hit["header"].split("|")) > 3 else ""
            region_str = hit["region"]
            try:
                colon = region_str.index(":")
                paren = region_str.index("(")
            except ValueError:
                continue
            scaffold = region_str[:colon]
            coords = region_str[colon + 1:paren]
            strand = region_str[paren + 1:paren + 2]
            r_start, r_end = coords.split("-")
            gff_nodes[motif_node] = (scaffold, int(r_start), int(r_end), strand)

    # Post-processing: hmm_align, column_cull, codon_map_nt
    kicked_headers: set = set()
    all_kicked_nodes: set = set()
    compress = args.compress
    input_nt_path = str(input_folder / "nt")
    table = args.table
    tmpdir = get_temp_dir()

    _debug_level = args.debug
    _log_dir = path.join(folder, "logs") if _debug_level else None

    jobs = []
    for aa_file in all_genes:
        gene_key = aa_file.removesuffix(".gz")
        recovered = gene_to_recovered.get(gene_key)
        motif = gene_to_motif.get(gene_key)
        jobs.append(GeneJob(
            aa_file=aa_file,
            input_aa_path=input_aa_path,
            input_nt_path=input_nt_path,
            out_aa_path=out_aa_path,
            out_nt_path=out_nt_path,
            recovered=recovered,
            motif_hits=motif,
            compress=compress,
            table=table,
            verbose=args.verbose,
            debug_level=_debug_level,
            log_dir=_log_dir,
        ))

    if args.processes <= 1:
        init_pool_worker(gff_nodes, tmpdir)
        results = [post_process_gene(job) for job in jobs]
    else:
        chunksize = max(1, len(jobs) // (args.processes * 4))
        with Pool(
            args.processes,
            initializer=init_pool_worker,
            initargs=(gff_nodes, tmpdir),
        ) as pool:
            results = pool.map(post_process_gene, jobs, chunksize=chunksize)

    for gene_kicked, gene_nodes in results:
        kicked_headers.update(gene_kicked)
        all_kicked_nodes.update(gene_nodes)

    # Filter kicked headers from GFF and recovered
    if kicked_headers:
        all_recovered = [r for r in all_recovered if r[1] not in kicked_headers]

        # Build set of kicked node names for GFF line filtering
        kicked_gff_nodes = set()
        for header in kicked_headers:
            fields = header.split("|")
            node_field = fields[3] if len(fields) > 3 else ""
            node_name = node_field.replace("NODE_", "")
            if node_name:
                kicked_gff_nodes.add(node_name)

        filtered_gff = []
        for line in all_gff_lines:
            parts = line.split("\t")
            if len(parts) >= 9:
                skip = False
                for attr in parts[8].split(";"):
                    attr = attr.strip()
                    if attr.startswith("Name="):
                        node_name = attr[5:].replace("NODE_", "")
                        if node_name in kicked_gff_nodes:
                            skip = True
                            break
                if skip:
                    continue
            filtered_gff.append(line)
        all_gff_lines = filtered_gff

    # Write logs
    if _debug_level:
        exon_log_dir = path.join(folder, "logs")
        makedirs(exon_log_dir, exist_ok=True)
        with open(path.join(exon_log_dir, "exonfinder.log"), "w") as f:
            f.write("\n".join(all_log))
        with open(path.join(exon_log_dir, "exonfinder_recovered.log"), "w") as f:
            f.write(f"# ExonFinder recovered exons: {len(all_recovered)}\n")
            f.write(f"# Gene\tHeader\tScaffold_Region\tScore\tAA_Sequence\tNT_Sequence\n")
            for gene_name, header, aa_seq, nt_seq, region, score, _ckey, _na, _nb in all_recovered:
                f.write(f"{gene_name}\t{header}\t{region}\t{score:.1f}\t{aa_seq}\t{nt_seq}\n")
        if motif_log:
            with open(path.join(exon_log_dir, "motif_scan.log"), "w") as f:
                f.write("\n".join(motif_log))

    # Rebuild cluster CSV
    cluster_insertions: Dict[Tuple[str, str], List[Tuple[str, str, str]]] = defaultdict(list)
    for _gene, exon_header, _aa, _nt, _region, _score, cluster_key, node_a_name, node_b_name in all_recovered:
        dp_node_field = exon_header.split("|")[3]
        dp_node_stripped = dp_node_field.replace("NODE_", "")
        cluster_insertions[(_gene, cluster_key)].append((dp_node_stripped, node_a_name, node_b_name))

    # Motif scan insertions: leading goes before the adjacent node, trailing goes after
    motif_insertions: Dict[str, List[Tuple[str, str, bool]]] = defaultdict(list)
    for mr in motif_results:
        gene = mr["gene"]
        for hit in mr["hits"]:
            motif_node = hit["header"].split("|")[3].replace("NODE_", "") if len(hit["header"].split("|")) > 3 else ""
            if motif_node:
                motif_insertions[gene].append((motif_node, hit["node_name"], hit["is_leading"]))

    def _node_matches(token, target):
        """Check if a CSV node token matches a target node name.

        Matches exactly, or by base ID (split on first '_'), but only
        when neither side is a compound (&&) node mismatching the
        other.  E.g. '116872_1' matches '116872', but '116872_1&&116873'
        does NOT match '116872', and '116869' does NOT match
        '116869_1&&116869'.
        """
        if token == target:
            return True
        # Compound vs non-compound: never match by base alone.
        if ("&&" in token) != ("&&" in target):
            return False
        return token.split("_")[0] == target.split("_")[0]

    def _apply_insertions(node_tokens, insertions):
        """Insert DP nodes into node_tokens in-place. Returns the mutated list."""
        for dp_node, after_node, before_node in insertions:
            # Only insert if both flanking nodes are present in this
            # row.  For isoform rows with cassette exons, the gap
            # between two alternatives only exists in the row that
            # contains both flanking nodes.  Inserting into a row
            # that lacks one flank would assign the DP node to the
            # wrong isoform.
            if before_node:
                if not any(_node_matches(t, before_node)
                           for t in node_tokens
                           if not t.startswith("DP_")):
                    continue
            inserted = False
            for ni, token in enumerate(node_tokens):
                if _node_matches(token, after_node):
                    node_tokens.insert(ni + 1, dp_node)
                    inserted = True
                    break
            if not inserted:
                continue
        return node_tokens

    csv_out = path.join(output_folder, "exonfinder_clusters.csv")
    if path.exists(cluster_csv_path):
        with open(cluster_csv_path) as fp:
            csv_lines = fp.readlines()

        with open(csv_out, "w") as fp:
            if csv_lines:
                fp.write(csv_lines[0])

            for line in csv_lines[1:]:
                stripped = line.rstrip("\n")
                if not stripped:
                    continue
                fields = stripped.split(",")
                if len(fields) < 7:
                    fp.write(line)
                    continue

                gene_file = fields[0].removesuffix(".gz")
                c_key = fields[1]

                if "_" in c_key:
                    base_key = c_key.rsplit("_", 1)[0]
                    base_ins = cluster_insertions.get((gene_file, base_key), [])
                    iso_ins = cluster_insertions.get((gene_file, c_key), [])
                    combined = base_ins + iso_ins
                    insertions = combined if combined else None
                else:
                    insertions = cluster_insertions.get((gene_file, c_key))

                m_ins = motif_insertions.get(gene_file, [])

                if not insertions and not m_ins:
                    # Still need to filter culled nodes for realigned genes
                    if all_kicked_nodes and (gene_file in gene_to_recovered or gene_file in gene_to_motif):
                        node_tokens = [t.strip() for t in fields[6].split("; ") if t.strip()]
                        node_tokens = [t for t in node_tokens if t not in all_kicked_nodes]
                        if not node_tokens:
                            continue
                        fields[6] = "; ".join(node_tokens)
                        fields[2] = str(len(node_tokens))
                        fp.write(",".join(fields) + "\n")
                    else:
                        fp.write(line)
                    continue

                node_tokens = [t.strip() for t in fields[6].split("; ") if t.strip()]
                if insertions:
                    node_tokens = _apply_insertions(node_tokens, insertions)

                # Apply motif insertions: leading → before adjacent node, trailing → after
                for motif_node, adj_node, is_leading in m_ins:
                    for ni, token in enumerate(node_tokens):
                        if _node_matches(token, adj_node):
                            if is_leading:
                                node_tokens.insert(ni, motif_node)
                            else:
                                node_tokens.insert(ni + 1, motif_node)
                            break

                if all_kicked_nodes:
                    node_tokens = [t for t in node_tokens if t not in all_kicked_nodes]
                if not node_tokens:
                    continue

                fields[6] = "; ".join(node_tokens)
                fields[2] = str(len(node_tokens))
                fp.write(",".join(fields) + "\n")

    # Write output GFF
    if resolve_gff_path and path.exists(resolve_gff_path):
        with open(resolve_gff_path) as fp:
            raw_lines = [line.rstrip("\n") for line in fp]

        version_line = ""
        seq_region_lines: Dict[str, str] = {}
        data_lines = []
        for line in raw_lines:
            if line.startswith("##gff-version"):
                version_line = line
            elif line.startswith("##sequence-region"):
                parts = line.split()
                if len(parts) >= 2:
                    seq_region_lines[parts[1]] = line
            elif line and not line.startswith("#"):
                data_lines.append(line)

        data_lines.extend(all_gff_lines)

        # Remove GFF entries for sequences culled by column_cull
        if all_kicked_nodes:
            filtered_data = []
            for line in data_lines:
                parts = line.split("\t")
                if len(parts) >= 9:
                    attrs = parts[8]
                    skip = False
                    for attr in attrs.split(";"):
                        attr = attr.strip()
                        if attr.startswith("Name="):
                            node_name = attr[5:].replace("NODE_", "")
                            if node_name in all_kicked_nodes:
                                skip = True
                                break
                    if skip:
                        continue
                filtered_data.append(line)
            data_lines = filtered_data

        def _gff_sort_key(line):
            parts = line.split("\t")
            scaffold = parts[0]
            try:
                start = int(parts[3])
            except (ValueError, IndexError):
                start = 0
            try:
                end = int(parts[4])
            except (ValueError, IndexError):
                end = 0
            return (scaffold, start, end)

        data_lines.sort(key=_gff_sort_key)

        gff_lines_out = [version_line] if version_line else []
        current_scaffold = None
        for line in data_lines:
            scaffold = line.split("\t", 1)[0]
            if scaffold != current_scaffold:
                current_scaffold = scaffold
                region_line = seq_region_lines.get(scaffold)
                if region_line:
                    gff_lines_out.append(region_line)
            gff_lines_out.append(line)

        orthoset = args.orthoset
        if orthoset:
            out_gff_name = f"{orthoset}_exonfinder_coords.gff"
        else:
            out_gff_name = path.basename(resolve_gff_path).replace("_resolve_", "_exonfinder_")
        out_gff_path = path.join(output_folder, out_gff_name)
        with open(out_gff_path, "w") as fp:
            fp.write("\n".join(gff_lines_out) + "\n")

    # --- Pseudogene detection ---
    out_gff_for_pseudo = None
    if resolve_gff_path and path.exists(resolve_gff_path):
        out_gff_for_pseudo = out_gff_path
    if out_gff_for_pseudo and path.exists(csv_out):
        pseudogene_detect.run(
            gff_path=out_gff_for_pseudo,
            csv_path=csv_out,
            aa_dir=out_aa_path,
            output_path=path.join(output_folder, "pseudogene_results.csv"),
            verbose=args.verbose,
        )

    # Clean up temp directory
    if path.exists(tmpdir):
        rmtree(tmpdir, ignore_errors=True)

    printv(
        f"ExonFinder: {total_gaps} gaps examined, {total_hits} exons recovered, "
        f"{motif_total_hits} motif hits, "
        f"{genome_count} scaffolds cached. Took {tk.differential():.2f}s",
        args.verbose,
    )

    return True


def main(args, sub_dir: str) -> bool:
    """Run the exonfinder entry point."""
    if isinstance(args.INPUT, list):
        return all(do_folder(folder, args, sub_dir) for folder in args.INPUT)
    if isinstance(args.INPUT, str):
        return do_folder(args.INPUT, args, sub_dir)
    return False