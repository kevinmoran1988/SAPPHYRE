import traceback
from collections import defaultdict
from multiprocessing import Process, Queue, connection as mp_connection
from multiprocessing.pool import Pool
from os import listdir, makedirs, path
import glob
import re
from shutil import rmtree
from tempfile import NamedTemporaryFile

from ..utils.timekeeper import KeeperMode, TimeKeeper
from ..utils.common import delete_empty_columns, get_orthoset, has_non_refrence_entry
from xxhash import xxh3_64
from ..utils.core import get_temp_dir, printv
from ..utils.parsers import parse_fasta, write_fasta
from ..utils import column_cull
from ..utils.low_complexity import is_low_complexity_nt
from . import (
    addfrags,
    clustalo,
    cluster_profile_align,
    codon_map_nt,
    famsa,
    mafft,
    hmm_align,
)
from sapphyre_tools import find_index_pair

_pool_aligner = None


def _is_coord_span(token: str) -> bool:
    """Return True when token matches genomic span format `start-end`."""
    left, sep, right = token.partition("-")
    return bool(sep) and left.isdigit() and right.isdigit()


def _make_exon_header(header: str, exon_index: int) -> str:
    """Build a split-exon header by inserting ``_E{n}`` into the NODE field.

    Given ``gene|clan|genome|NODE_xxx|frame|count`` (with optional trailing
    coord/strand fields) returns ``gene|clan|genome|NODE_xxx_E{n}|frame|count``
    so that downstream ``header.split("|")[4]`` still yields the frame as an
    integer and the NODE name is unique per exon.
    """
    fields = header.split("|")
    if len(fields) >= 4:
        fields[3] = f"{fields[3]}_E{exon_index}"
    else:
        # Fallback: append to whole header.
        return f"{header}_E{exon_index}"
    return "|".join(fields)


def _candidate_header_fields(header: str) -> list[str]:
    """Return header fields with optional genomic coord/strand suffix removed."""
    fields = header.split("|")
    if len(fields) >= 6 and _is_coord_span(fields[-2]) and fields[-1] in {"+", "-"}:
        return fields[:-2]
    return fields


def _sort_records_by_input_order(
    records: list[tuple[str, str]],
    input_order: dict[str, int],
) -> list[tuple[str, str]]:
    """Return records sorted by original input header order."""
    indexed_records = list(enumerate(records))
    indexed_records.sort(
        key=lambda item: (input_order.get(item[1][0], float("inf")), item[0])
    )
    return [record for _, record in indexed_records]


def _init_pool_worker(aligner_instance):
    """Initialize a pool worker with a shared aligner instance.

    Args:
    ----
        aligner_instance (Any): Value for aligner instance.
    Returns:
    -------
        None: None.
    """
    global _pool_aligner
    _pool_aligner = aligner_instance


def _pool_align_gene(gene):
    """Align one gene using the shared pool aligner.

    Args:
    ----
        gene (Any): Gene identifier.
    Returns:
    -------
        Any: Computed result for  pool align gene.
    """
    try:
        return _pool_aligner.align(gene, assigned_threads=1)
    except Exception as e:
        print(f"Error aligning {gene}: {e}\n{traceback.format_exc()}")
        return False


class Aligner:
    def __init__(
        self,
        is_genome,
        gene_finding_mode,
        reference_align_method,
        candidate_align_method,
        aa_path,
        nt_path,
        aa_result_path,
        nt_result_path,
        reference_input,
        available_processes,
        tmpdir,
        compress,
        verbose,
        debug,
        table,
        disable_column_cull,
        log_dir,
    ):
        """Initialize a Aligner instance.

        Args:
        ----
            is_genome (Any): Boolean flag controlling whether to genome.
            reference_align_method (Any): Value for reference align method.
            candidate_align_method (Any): Value for candidate align method.
            aa_path (Any): Path to amino-acid FASTA data.
            nt_path (Any): Path to nucleotide FASTA data.
            aa_result_path (Any): Path to aa result.
            nt_result_path (Any): Path to nt result.
            reference_input (Any): Value for reference input.
            available_processes (Any): Value for available processes.
            tmpdir (Any): Temporary directory used to create intermediate files.
            compress (Any): Whether to gzip-compress output files.
            verbose (Any): Verbosity level.
            debug (Any): Debug level.
            table (Any): Value for table.
            disable_column_cull (Any): Boolean flag controlling whether to column cull.
            log_dir (Any): Directory containing log.
        Returns:
        -------
            None: None.
        """
        self.aa_path = aa_path
        self.nt_path = nt_path

        self.aa_result_path = aa_result_path
        self.nt_result_path = nt_result_path

        self.gene_finding_mode = gene_finding_mode
        self.reference_align_method = reference_align_method
        self.candidate_align_method = candidate_align_method

        self.aligner = None
        self.available_processes = available_processes

        self.reference_input = reference_input
        self.is_genome = is_genome

        self.compress = compress
        self.tmpdir = tmpdir
        self.verbose = verbose
        self.debug = debug
        self.table = table
        self.disable_column_cull = disable_column_cull
        self.log_dir = log_dir

    def calculate_threads(self, gene):
        """Determines the optimal thread count for a specific gene based on file size.

        Args:
        ----
            gene (Any): Gene identifier.
        Returns:
        -------
            Any: Computed result for calculate threads.
        """
        file_path = self.aa_path.format(gene)
        if not path.exists(file_path):
            file_path += ".gz"

        try:
            size = path.getsize(file_path)
        except OSError:
            return 1

        if size < 1024 * 10:
            return 1
        elif size < 1024 * 50:
            return max(1, min(self.available_processes, 2))
        elif size < 1024 * 100:
            return max(1, min(self.available_processes, 3))
        else:
            return max(1, min(self.available_processes, 4))

    def output_sequences(
        self,
        align_method_used,
        aa_output_path,
        nt_source_path,
        nt_output_path,
        aligned_sequences,
        reinsertions,
        gene,
        original_headers,
        targets,
        candidate_input_order,
    ):
        """Build and write final AA/NT outputs for one gene.

        Args:
        ----
            align_method_used (Any): Value for align method used.
            aa_output_path (Any): Destination path template for amino-acid outputs.
            nt_source_path (Any): Path to nt source.
            nt_output_path (Any): Destination path template for nucleotide outputs.
            aligned_sequences (Any): Value for aligned sequences.
            reinsertions (Any): Value for reinsertions.
            gene (Any): Gene identifier.
            original_headers (Any): Value for original headers.
            targets (Any): Value for targets.
        Returns:
        -------
            Any: Tuple containing computed output values.
        """
        output = []
        references = []
        for header, seq in aligned_sequences:
            if header.endswith("."):
                references.append((header, seq))
                continue

            if header in targets:
                header = targets[header]
                references.append((header, seq))
                continue
            
            if header in original_headers:
                header = original_headers[header]
            else:
                continue

            if header in reinsertions:
                for insertion_header in reinsertions[header]:
                    output.append((insertion_header, seq))
            output.append((header, seq))

        if self.is_genome:
            output = _sort_records_by_input_order(output, candidate_input_order)
        else:
            output.sort(key=lambda x: find_index_pair(x[1], "-")[0])

        result_path = aa_output_path.format(gene)
        nt_cull_map = {}
        gff_cull_map = {}
        column_cull_ran = (
            align_method_used in ("hmmalign", "frags") and not self.disable_column_cull
        )
        if column_cull_ran:
            pre_cull_candidates = {header for header, _ in output}

            # Load candidate nucleotide sequences so that
            # _mask_retained_introns can check for splice-site
            # boundaries in addition to stop codons.
            cull_nt_seqs = None
            if self.is_genome:
                nt_cull_src = nt_source_path.format(gene)
                if not path.exists(nt_cull_src) and path.exists(nt_cull_src + ".gz"):
                    nt_cull_src += ".gz"
                if path.exists(nt_cull_src):
                    cull_nt_seqs = {
                        h: s for h, s in parse_fasta(nt_cull_src)
                        if h in pre_cull_candidates
                    }

            final_records, nt_cull_map, gff_cull_map, gff_intron_split_map, exon_split_map = column_cull.cull_columns(
                references + output,
                nt_seqs=cull_nt_seqs,
                debug=self.debug,
                log_dir=self.log_dir,
            )
            post_cull_headers = {header for header, _ in final_records}
            kicked_headers = pre_cull_candidates - post_cull_headers
        else:
            final_records = references + output
            gff_intron_split_map = {}
            exon_split_map = {}
            kicked_headers = set()

        # -- Low-complexity nucleotide scan --
        # Read the NT source for candidates that survived column cull and
        # flag any whose underlying nucleotide sequence is low-complexity
        # (microsatellites, homopolymers, short-period tandem repeats).
        # Flagged sequences are removed from final_records and added to
        # kicked_headers so they are excluded from AA, NT, and GFF output.
        if self.is_genome:
            nt_check_path = self.nt_path.format(gene)
            if not path.exists(nt_check_path) and path.exists(nt_check_path + ".gz"):
                nt_check_path += ".gz"
            candidate_headers = {
                header for header, _ in final_records if not header.endswith(".")
            }
            if candidate_headers and path.exists(nt_check_path):
                lc_kicked = set()
                for header, seq in parse_fasta(nt_check_path):
                    if header not in candidate_headers:
                        continue
                    if is_low_complexity_nt(seq):
                        lc_kicked.add(header)
                if lc_kicked:
                    printv(
                        f"{gene}: removed {len(lc_kicked)} low-complexity sequence(s)",
                        self.verbose,
                        2,
                    )
                    final_records = [
                        (h, s) for h, s in final_records if h not in lc_kicked
                    ]
                    kicked_headers |= lc_kicked

        gff_culls = {}
        gff_intron_culls = {}
        temp_nt = None
        if has_non_refrence_entry(final_records):
            write_fasta(aa_output_path.format(gene), final_records, self.compress)

            nt_path = nt_source_path.format(gene)
            if not path.exists(nt_path) and path.exists(nt_path + ".gz"):
                nt_path += ".gz"
            nt_out = nt_output_path.format(gene)
            nt_path_for_codon = nt_path
            kept_headers = {
                header for header, _ in final_records if not header.endswith(".")
            }
            adjusted_nt = None
            if column_cull_ran:
                adjusted_nt = []
                for header, seq in parse_fasta(nt_path):
                    if header not in kept_headers:
                        continue
                    drops = nt_cull_map.get(header)
                    if drops:
                        codons = [seq[i : i + 3] for i in range(0, len(seq), 3)]
                        for idx in sorted(set(drops), reverse=True):
                            if 0 <= idx < len(codons):
                                codons.pop(idx)
                        seq = "".join(codons)
                    adjusted_nt.append((header, seq))

                # Split AA and NT entries for sequences with internal introns.
                # Each exon becomes a separate FASTA entry so that genomic
                # coordinates stay correct downstream.
                if exon_split_map:
                    min_exon_res = 10
                    split_final = []
                    for header, aa_seq in final_records:
                        if header not in exon_split_map:
                            split_final.append((header, aa_seq))
                            continue
                        exons = exon_split_map[header]
                        drops = nt_cull_map.get(header, set())

                        # Build the set of original residue indices that were
                        # kept (not dropped) — in order.
                        orig_res_count = sum(1 for c in aa_seq if c != "-")
                        # We need the total original residues for this header.
                        # The exon segments span original residue space; kept
                        # residues are those in an exon segment and not in drops.
                        all_exon_residues = set()
                        for ex_start, ex_count in exons:
                            all_exon_residues.update(range(ex_start, ex_start + ex_count))

                        # Map each non-gap position in the aligned AA to its
                        # rank among kept residues, then assign to an exon.
                        # The kept residues in the aligned AA appear in order of
                        # their original residue index (minus dropped ones).
                        # Reconstruct which original index each kept residue had.
                        kept_orig_indices = sorted(all_exon_residues - drops)

                        # Assign each kept original residue to its exon index.
                        orig_to_exon = {}
                        for ei, (ex_start, ex_count) in enumerate(exons):
                            for r in range(ex_start, ex_start + ex_count):
                                if r not in drops:
                                    orig_to_exon[r] = ei

                        # Walk the aligned AA and assign each non-gap char to an exon.
                        n_exons = len(exons)
                        exon_aa_chars = [[] for _ in range(n_exons)]  # list of (col_idx, char)
                        kept_idx = 0
                        for col, ch in enumerate(aa_seq):
                            if ch != "-":
                                if kept_idx < len(kept_orig_indices):
                                    orig_r = kept_orig_indices[kept_idx]
                                    ei = orig_to_exon.get(orig_r, 0)
                                    exon_aa_chars[ei].append((col, ch))
                                kept_idx += 1

                        # Build per-exon aligned AA sequences.  Each exon keeps
                        # its columns and gaps everything else.  The full
                        # alignment width is preserved so that all records
                        # remain compatible with the shared reference alignment.
                        hdr_fields = header.split("|")
                        frame_val = int(hdr_fields[4]) if len(hdr_fields) > 4 and hdr_fields[4].lstrip("-").isdigit() else 1
                        emit_order = list(range(n_exons))
                        if frame_val < 0:
                            emit_order = emit_order[::-1]

                        # Exon segments smaller than min_exon_res are
                        # too short to stand alone.  Treat them as empty
                        # so the sequence stays unsplit rather than
                        # producing a tiny orphan FASTA entry whose GFF
                        # segment may collapse after edge trims.
                        for ei in range(n_exons):
                            if len(exon_aa_chars[ei]) < min_exon_res:
                                exon_aa_chars[ei] = []

                        # If only one exon survived the drops, don't split;
                        # use the original header to stay consistent with the
                        # unsplit GFF entry.
                        non_empty_count = sum(1 for ei in range(n_exons) if exon_aa_chars[ei])
                        use_split_headers = non_empty_count > 1

                        if not use_split_headers:
                            # AA collapsed to one entry -- prevent GFF
                            # from splitting into multiple exon rows.
                            gff_intron_split_map.pop(header, None)

                        label = 0
                        for ei in emit_order:
                            if not exon_aa_chars[ei]:
                                continue
                            label += 1
                            cols_in_exon = {c for c, _ in exon_aa_chars[ei]}
                            exon_seq_chars = []
                            for col, ch in enumerate(aa_seq):
                                if ch != "-" and col not in cols_in_exon:
                                    exon_seq_chars.append("-")
                                else:
                                    exon_seq_chars.append(ch)
                            if use_split_headers:
                                exon_header = _make_exon_header(header, label)
                            else:
                                exon_header = header
                            split_final.append((exon_header, "".join(exon_seq_chars)))

                    final_records = split_final

                    # Now split the adjusted NT the same way.
                    split_nt = []
                    for header, nt_seq in adjusted_nt:
                        orig_header = header  # adjusted_nt uses original headers
                        if orig_header not in exon_split_map:
                            split_nt.append((header, nt_seq))
                            continue
                        exons = exon_split_map[orig_header]
                        drops = nt_cull_map.get(orig_header, set())

                        # The adjusted NT has already had dropped codons removed.
                        # The remaining codons correspond to kept original residue
                        # indices, in order.
                        all_exon_residues = set()
                        for ex_start, ex_count in exons:
                            all_exon_residues.update(range(ex_start, ex_start + ex_count))
                        kept_orig_indices = sorted(all_exon_residues - drops)

                        # Assign kept residues to exons.
                        orig_to_exon = {}
                        for ei, (ex_start, ex_count) in enumerate(exons):
                            for r in range(ex_start, ex_start + ex_count):
                                if r not in drops:
                                    orig_to_exon[r] = ei

                        # Split NT codons by exon.
                        codons = [nt_seq[i:i + 3] for i in range(0, len(nt_seq), 3)]
                        n_exons = len(exons)
                        exon_codons = [[] for _ in range(n_exons)]
                        for ci, orig_r in enumerate(kept_orig_indices):
                            if ci < len(codons):
                                ei = orig_to_exon.get(orig_r, 0)
                                exon_codons[ei].append(codons[ci])

                        nt_fields = orig_header.split("|")
                        nt_frame_val = int(nt_fields[4]) if len(nt_fields) > 4 and nt_fields[4].lstrip("-").isdigit() else 1
                        nt_emit_order = list(range(n_exons))
                        if nt_frame_val < 0:
                            nt_emit_order = nt_emit_order[::-1]

                        nt_non_empty = sum(1 for ei in range(n_exons) if len(exon_codons[ei]) >= min_exon_res)
                        for ei in range(n_exons):
                            if len(exon_codons[ei]) < min_exon_res:
                                exon_codons[ei] = []
                        nt_use_split = nt_non_empty > 1

                        nt_label = 0
                        for ei in nt_emit_order:
                            if not exon_codons[ei]:
                                continue
                            nt_label += 1
                            if nt_use_split:
                                exon_header = _make_exon_header(orig_header, nt_label)
                            else:
                                exon_header = orig_header
                            split_nt.append((exon_header, "".join(exon_codons[ei])))

                    adjusted_nt = split_nt

                with NamedTemporaryFile(dir=self.tmpdir, delete=False) as temp_nt:
                    nt_path_for_codon = temp_nt.name

                # Rewrite the AA output if splits were applied so that
                # codon_map_nt sees the split headers.
                if exon_split_map:
                    write_fasta(aa_output_path.format(gene), final_records, self.compress)
                    result_path = aa_output_path.format(gene)
            else:
                adjusted_nt = [
                    (header, seq)
                    for header, seq in parse_fasta(nt_path)
                    if header in kept_headers
                ]
                with NamedTemporaryFile(dir=self.tmpdir, delete=False) as temp_nt:
                    nt_path_for_codon = temp_nt.name

            aa_candidate_headers = [
                header for header, _ in final_records if not header.endswith(".")
            ]
            adjusted_nt_by_header = {header: seq for header, seq in adjusted_nt}
            missing_nt_headers = [
                header
                for header in aa_candidate_headers
                if header not in adjusted_nt_by_header
            ]
            if missing_nt_headers:
                printv(
                    f"ERROR CAUGHT in {gene}: {len(missing_nt_headers)} AA header(s) are missing from the NT handoff after filtering",
                    self.verbose,
                    0,
                )
                return False, {}, {}

            adjusted_nt = [
                (header, adjusted_nt_by_header[header]) for header in aa_candidate_headers
            ]
            write_fasta(nt_path_for_codon, adjusted_nt, False)

            codon_map_nt.align_nt(
                result_path,
                nt_path_for_codon,
                nt_out,
                self.table,
                self.verbose,
                self.compress,
            )

            if not self.is_genome:
                return True, {}, {}

            seen_orig_headers = set()
            for header, _ in final_records:
                if header.endswith("."):
                    continue
                parts = _candidate_header_fields(header)
                if len(parts) < 5:
                    continue
                node_field = parts[3]
                # For split-exon records, recover the original header to
                # look up cull/intron data.  Only process once per original.
                orig_node_field = re.sub(r"_E\d+$", "", node_field)
                is_split = orig_node_field != node_field
                if is_split:
                    orig_header = header.replace(node_field, orig_node_field)
                    if orig_header in seen_orig_headers:
                        continue
                    seen_orig_headers.add(orig_header)
                else:
                    orig_header = header

                gene_name = parts[0]
                node_name = orig_node_field.replace("NODE_", "")
                frame = parts[4]
                if not frame.lstrip("-").isdigit():
                    continue

                culls = gff_cull_map.get(orig_header)
                if culls:
                    gff_culls[(gene_name, node_name, frame)] = culls

                intron_splits = gff_intron_split_map.get(orig_header)
                if intron_splits:
                    gff_intron_culls[(gene_name, node_name, frame)] = intron_splits

            # Sequences removed entirely by column cull (e.g. kicked for
            # length) still have features in the GFF that must be deleted.
            # Mark them with None so apply_gff_culls drops the feature.
            for header in kicked_headers:
                parts = _candidate_header_fields(header)
                if len(parts) < 5:
                    continue
                node_field = parts[3]
                gene_name = parts[0]
                node_name = node_field.replace("NODE_", "")
                frame = parts[4]
                if not frame.lstrip("-").isdigit():
                    continue
                gff_culls[(gene_name, node_name, frame)] = None

        if temp_nt:
            del temp_nt

        return True, gff_culls, gff_intron_culls

    def align(self, gene, assigned_threads=None):
        # Default to max if not specified, though the scheduler should always specify
        """Align sequences.

        Args:
        ----
            gene (Any): Gene identifier.
            assigned_threads (Any): Value for assigned threads.
        Returns:
        -------
            Any: Computed result for align.
        """
        if assigned_threads is None:
            assigned_threads = self.available_processes

        candidates = []
        this_aa_path = self.aa_path.format(gene)
        if not path.exists(this_aa_path):
            this_aa_path += ".gz"

        original_headers = {}
        target_dict = {}
        reinsertions = defaultdict(list)
        candidate_input_order = {}

        primary = {}
        sequence_index = 0
        input_index = 0
        for header, seq in parse_fasta(this_aa_path):
            if header.endswith("."):
                target_dict[_candidate_header_fields(header)[2]] = header
                continue

            input_index += 1
            candidate_input_order[header] = input_index
            seqhash = xxh3_64(seq)
            if seqhash not in primary:
                primary[seqhash] = header
            else:
                reinsertions[primary[seqhash]].append(header)
                continue

            sequence_index += 1
            original_headers[str(sequence_index)] = header
            candidates.append((str(sequence_index), seq))

        references = []
        reference_gene_path = self.reference_input.format(gene)
        if not path.exists(reference_gene_path):
            reference_gene_path += ".gz"

        ref_paths = []
        subgroups_merged = False
        if path.exists(reference_gene_path):
            ref_paths = [reference_gene_path]
            # Check for iteration subgroup files alongside the base file.
            # Subgroups use an underscore separator (e.g. gene_group1.aln.fa).
            ref_dir = path.dirname(reference_gene_path)
            template_base = path.basename(self.reference_input)
            suffix = template_base.replace("{}", "")  # e.g. ".aln.fa"
            base_variants = {reference_gene_path, reference_gene_path + ".gz",
                             reference_gene_path.removesuffix(".gz")}
            for pattern in [f"*{gene}_*{suffix}", f"*{gene}_*{suffix}.gz"]:
                for p in sorted(glob.glob(path.join(ref_dir, pattern))):
                    if p not in base_variants:
                        ref_paths.append(p)
            subgroups_merged = len(ref_paths) > 1
        else:
            # Fallback: no base file at all — search broadly
            ref_dir = path.dirname(self.reference_input)
            template_base = path.basename(self.reference_input)
            suffix = template_base.replace("{}", "")
            for pattern in [f"*{gene}*{suffix}", f"*{gene}*{suffix}.gz"]:
                ref_paths.extend(sorted(glob.glob(path.join(ref_dir, pattern))))
            if not ref_paths:
                printv(
                    f"WARNING: No reference files found for {gene}",
                    self.verbose,
                    0,
                )
            subgroups_merged = len(ref_paths) > 1

        # When subgroup files are merged, all refs must be degapped
        # regardless of reference_align_method since MSA lengths differ.
        force_degap = subgroups_merged

        MAX_REFS_PER_FILE = 100
        MAX_MERGED_REFS = 300
        # When merging subgroups, distribute the global cap evenly across files.
        # Otherwise each file is independently capped.
        num_files = len(ref_paths) or 1
        per_file_cap = max(1, MAX_MERGED_REFS // num_files) if subgroups_merged else MAX_REFS_PER_FILE

        seen_headers = set()
        for ref_path in ref_paths:
            file_count = 0
            for header, seq in parse_fasta(ref_path, True):
                header = header.split(" ", 1)[0]
                # Deduplicate refs across base + subgroup files
                if header in seen_headers:
                    continue
                seen_headers.add(header)

                if (
                    force_degap
                    or self.reference_align_method not in {"base", "existing"}
                    or self.candidate_align_method == "famsa"
                ):
                    seq = seq.replace("-", "")

                if self.reference_align_method == "existing" and not subgroups_merged:
                    references.append((header, seq))
                    file_count += 1
                    continue

                if header not in target_dict:
                    if self.gene_finding_mode != "multi":
                        # For non-multi GFM, only retain references already present in input.
                        continue
                    base_name = header.replace(gene + "_", "")
                    new_header = f"{gene}|{base_name}|{header}|."
                    target_dict[header] = new_header

                references.append((target_dict[header], seq))
                file_count += 1
                if num_files > 1 and file_count >= per_file_cap:
                    break

            if subgroups_merged and len(references) >= MAX_MERGED_REFS:
                break

        if self.candidate_align_method == "famsa":
            sequences = candidates + references
            # Famsa instantiated here with assigned threads (currently forced to 1)
            famsa_runner = famsa.FamsaAligner(1)
            aligned_sequences = famsa_runner.align(sequences)
            return self.output_sequences(
                self.candidate_align_method,
                self.aa_result_path,
                self.nt_path,
                self.nt_result_path,
                aligned_sequences,
                reinsertions,
                gene,
                original_headers,
                target_dict,
                candidate_input_order,
            )

        # Determine effective reference alignment method for this gene.
        # When subgroup files were merged, refs are degapped and must be
        # realigned even if the configured method is "existing" or "base".
        effective_ref_method = self.reference_align_method
        if subgroups_merged and effective_ref_method in {"base", "existing"}:
            effective_ref_method = "famsa"

        if effective_ref_method == "base":
            reference_alignment = delete_empty_columns(references)

        elif effective_ref_method == "existing":
            reference_alignment = references

        elif effective_ref_method == "clustalo":
            # IMPORTANT: clustalo reference alignment should always be 1 thread
            reference_alignment = clustalo.align(
                references,
                1,
                self.tmpdir,
            )

        elif effective_ref_method == "mafft":
            # MAFFT benefits from threads
            reference_alignment = mafft.align(
                references,
                assigned_threads,
                self.tmpdir,
            )

        elif effective_ref_method == "famsa":
            famsa_runner = famsa.FamsaAligner(1)
            reference_alignment = famsa_runner.align(references)

        if self.candidate_align_method == "frags":
            # MAFFT addfrags benefits from threads
            aligned_sequences = addfrags.align(
                reference_alignment,
                candidates,
                assigned_threads,
                self.tmpdir,
            )

        elif self.candidate_align_method == "profile":
            # IMPORTANT: do not thread clustalo for profile workflow
            aligned_sequences = cluster_profile_align.align(
                candidates,
                reference_alignment,
                1,
                self.tmpdir,
                target_dict,
            )
        elif self.candidate_align_method == "hmmalign":
            aligned_sequences = hmm_align.align(
                candidates,
                reference_alignment,
                self.tmpdir,
                target_dict,
            )

        return self.output_sequences(
            self.candidate_align_method,
            self.aa_result_path,
            self.nt_path,
            self.nt_result_path,
            aligned_sequences,
            reinsertions,
            gene,
            original_headers,
            target_dict,
            candidate_input_order,
        )


def run_alignment_wrapper(aligner_instance, gene, threads, queue):
    """Wrapper function to run align in a separate process and put result in queue.

    Args:
    ----
        aligner_instance (Any): Value for aligner instance.
        gene (Any): Gene identifier.
        threads (Any): Number of worker threads/processes to use.
        queue (Any): Multiprocessing queue used to send results.
    Returns:
    -------
        None: None.
    """
    try:
        result = aligner_instance.align(gene, assigned_threads=threads)
        queue.put(result)
    except Exception as e:
        print(f"Error aligning {gene}: {e}\n{traceback.format_exc()}")
        queue.put(False)


def main(args, is_genome, is_second_run):
    """Run the   init   entry point.

    Args:
    ----
        args (Any): Parsed command-line arguments.
        is_genome (Any): Boolean flag controlling whether to genome.
        is_second_run (Any): Boolean flag controlling whether to second run.
    Returns:
    -------
        Any: Status/result produced by the main workflow.
    """
    tk = TimeKeeper(KeeperMode.DIRECT)
    input_folder = args.INPUT
    reference_align_method = args.ref_align_method
    candidate_align_method = args.candidate_align_method

    if is_second_run:
        reference_align_method = "mafft"

    orthoset_input = args.orthoset_input
    chosen_orthoset = args.orthoset
    orthoset_path = get_orthoset(orthoset_input, chosen_orthoset, input_folder)
    base = path.basename(input_folder)

    printv(f"Processing: {base}", args.verbose, 0)

    orthoset_ref_sources = [
        ("final", "{}.aln.fa"),
        ("cleaned", "{}.aln.fa"),
        ("trimmed", "{}.aln.fa"),
        ("aln", "{}.aln.fa"),
        ("raw", "{}.fa"),
    ]

    reference_input = None
    top_path = path.join(input_folder, "top")
    if path.exists(top_path):
        reference_input = path.join(top_path, "{}.aln.fa")
    else:
        for source, template in orthoset_ref_sources:
            ref_path = path.join(orthoset_path, source)
            if path.exists(ref_path):
                reference_input = path.join(ref_path, template)
                break

    if reference_input is None:
        msg = "No reference alignment source found."
        raise FileNotFoundError(msg)

    aa_path = path.join(input_folder, "aa", "{}.aa.fa")
    nt_path = path.join(input_folder, "nt", "{}.nt.fa")

    align_path = path.join(input_folder, "align")
    if args.overwrite:
        rmtree(align_path, ignore_errors=True)

    aa_result_path = path.join(input_folder, "align", "aa", "{}.aa.fa")
    nt_result_path = path.join(input_folder, "align", "nt", "{}.nt.fa")

    makedirs(path.join(input_folder, "align", "aa"), exist_ok=True)
    makedirs(path.join(input_folder, "align", "nt"), exist_ok=True)

    available_processes = args.processes

    # We no longer strictly divide processes by threads.
    # We allow the scheduler to fit blocks of threads into the available_processes space.
    aligner = Aligner(
        is_genome=is_genome,
        gene_finding_mode=args.gene_finding_mode,
        reference_align_method=reference_align_method,
        candidate_align_method=candidate_align_method,
        aa_path=aa_path,
        nt_path=nt_path,
        aa_result_path=aa_result_path,
        nt_result_path=nt_result_path,
        reference_input=reference_input,
        available_processes=available_processes,
        tmpdir=get_temp_dir(),
        compress=args.compress,
        verbose=args.verbose,
        debug=args.debug,
        table=args.table,
        disable_column_cull=args.disable_column_cull,
        log_dir=input_folder,
    )

    genes = [
        gene.split(".")[0]
        for gene in listdir(path.join(input_folder, "aa"))
        if gene.rsplit(".", 1)[1] in {"fa", "gz", "fq", "fastq", "fasta"}
    ]
    ran_genes = []

    if args.processes > 1:
        printv(
            f"Aligning using dynamic threads on {available_processes} total cores.",
            args.verbose,
            2,
        )
        jobs_to_run = []
        for gene in genes:
            if not args.overwrite and (
                path.exists(aa_result_path.format(gene))
                or path.exists(aa_result_path.format(gene) + ".gz")
            ):
                continue
            jobs_to_run.append(gene)
        ran_genes = list(jobs_to_run)

        prioritized_jobs = []

        mafft_involved = (reference_align_method == "mafft") or (
            candidate_align_method == "frags"
        )

        for gene in jobs_to_run:
            if mafft_involved:
                cost = aligner.calculate_threads(gene)
            else:
                cost = 1
            prioritized_jobs.append((gene, cost))

        prioritized_jobs.sort(key=lambda x: x[1], reverse=True)

        if not mafft_involved:
            # Fast path: many small genes, fixed 1-thread cost.
            chunk = max(
                1, min(100, len(jobs_to_run) // max(1, available_processes * 4))
            )
            with Pool(
                processes=available_processes,
                initializer=_init_pool_worker,
                initargs=(aligner,),
            ) as pool:
                cluster_logs = list(
                    pool.imap_unordered(_pool_align_gene, jobs_to_run, chunksize=chunk)
                )
        else:
            active_processes = []
            current_core_usage = 0
            cluster_logs = []
            results_queue = Queue()

            while prioritized_jobs or active_processes:

                for p, p_threads in active_processes[:]:
                    if not p.is_alive():
                        p.join()
                        active_processes.remove((p, p_threads))
                        current_core_usage -= p_threads
                        cluster_logs.append(results_queue.get())

                if prioritized_jobs:
                    next_gene, next_req_threads = prioritized_jobs[0]

                    can_run = False
                    if current_core_usage == 0:
                        can_run = True
                    elif (current_core_usage + next_req_threads) <= available_processes:
                        can_run = True

                    if can_run:
                        prioritized_jobs.pop(0)  # Remove from queue
                        printv(
                            f"Adding {next_gene} with {next_req_threads} threads to queue.",
                            args.verbose,
                            2,
                        )
                        # Launch Process
                        p = Process(
                            target=run_alignment_wrapper,
                            args=(aligner, next_gene, next_req_threads, results_queue),
                        )
                        p.start()

                        active_processes.append((p, next_req_threads))
                        current_core_usage += next_req_threads
                        continue

                if active_processes:
                    # Avoid indefinite hang if a worker wedges.
                    mp_connection.wait(
                        [p.sentinel for p, _ in active_processes], timeout=1.0
                    )
            expected_results = len(ran_genes)
            if len(cluster_logs) < expected_results:
                missing = expected_results - len(cluster_logs)
                printv(
                    f"Warning: {missing} alignments missing results; marking as failed.",
                    args.verbose,
                    1,
                )
                cluster_logs.extend([False] * missing)
    else:
        if candidate_align_method == "famsa":
            aligner.aligner = famsa.FamsaAligner(1)
        cluster_logs = []
        for gene in genes:
            if not args.overwrite and (
                path.exists(aa_result_path.format(gene))
                or path.exists(aa_result_path.format(gene) + ".gz")
            ):
                continue
            ran_genes.append(gene)
            cluster_logs.append(aligner.align(gene))

    gff_culls = {}
    gff_intron_culls = {}
    success = True
    for result in cluster_logs:
        if isinstance(result, tuple):
            ok, culls, *rest = result
            success = success and ok
            if culls:
                gff_culls.update(culls)
            if rest and rest[0]:
                gff_intron_culls.update(rest[0])
        else:
            success = success and bool(result)

    can_write_gff = args.overwrite or len(ran_genes) == len(genes)
    if (gff_culls or gff_intron_culls) and can_write_gff:
        source_gff = path.join(input_folder, "coords", f"{args.orthoset}_coords.gff")
        output_gff = path.join(
            input_folder, "coords", f"{args.orthoset}_column_cull_coords.gff"
        )
        if path.exists(source_gff):
            _, contained_kicked = column_cull.apply_gff_culls(
                source_gff, output_gff, gff_culls, gff_intron_culls
            )

            # Mirror containment kicks to AA and NT FASTA files.
            # The killed names are GFF Name values (e.g. "686393&&686393_1_E1").
            # In the FASTA header the node field is "NODE_" + name.
            if contained_kicked:
                kicked_node_fields = {
                    f"NODE_{n}" for n in contained_kicked
                }
                for gene in ran_genes:
                    for fasta_path in (
                        aa_result_path.format(gene),
                        nt_result_path.format(gene),
                    ):
                        gz_path = fasta_path + ".gz"
                        actual_path = (
                            gz_path if path.exists(gz_path) else fasta_path
                        )
                        if not path.exists(actual_path):
                            continue
                        records = list(parse_fasta(actual_path))
                        filtered = [
                            (h, s) for h, s in records
                            if h.split("|")[3] not in kicked_node_fields
                        ]
                        if len(filtered) < len(records):
                            write_fasta(actual_path, filtered, args.compress)

    printv(
        f"Done! Took {tk.differential():.2f}s.",
        args.verbose,
    )
    return success
