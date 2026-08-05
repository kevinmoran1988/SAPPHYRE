from multiprocessing.pool import Pool
from os import path
from pathlib import Path

from msgspec import Struct
from sapphyre_tools import (
    dumb_consensus,
    dumb_consensus_dupe,
    consensus_distance,
    find_index_pair,
)
from ..utils.common import log_worker_errors, run_root, to_percent
from ..utils.parsers import parse_fasta, write_fasta
from ..utils.core import log_step, logerr, logv

ALLOWED_EXTENSIONS = (".fa", ".fas", ".fasta", ".fa", ".gz", ".fq", ".fastq")


class Record(Struct):
    id: str
    seq: str

    def __str__(self):
        """Return a string representation of this object.

        Args:
        ----
            None
        Returns:
        -------
            Any: Computed result for   str  .
        """
        return f">{self.id}\n{self.seq}\n"

    def get_pair(self):
        """Return pair.

        Args:
        ----
            None
        Returns:
        -------
            Any: Tuple containing computed output values.
        """
        return (self.id, self.seq)


def folder_check(taxa_path: Path) -> Path:
    """Create subfolders 'aa' and 'nt' to given path.

    Args:
    ----
        taxa_path (Path): Path to taxa.
    Returns:
    -------
        Path: Tuple containing computed output values.
    """
    aa_folder = Path(taxa_path, "aa")
    nt_folder = Path(taxa_path, "nt")

    aa_folder.mkdir(parents=True, exist_ok=True)
    nt_folder.mkdir(parents=True, exist_ok=True)

    # if debug:
    logs_folder = Path(taxa_path, "logs")
    logs_folder.mkdir(parents=True, exist_ok=True)
    aa_log_path = Path(logs_folder, "aa_fail.log")
    with open(aa_log_path, "w") as log:
        log.write("id\tdistance\tthreshold\n")
    nt_log_path = Path(logs_folder, "nt_fail.log")
    with open(nt_log_path, "w") as log:
        log.write("id\tdistance\tthreshold\n")
    return aa_log_path, nt_log_path
    # else:
    #     return None


def bundle_seqs_and_dupes(sequences: list):
    """Pairs each record object with its dupe count from prepare and reporter databases.

    Args:
    ----
        sequences (list): Sequence records to process.
    Returns:
    -------
        Any: Computed result for bundle seqs and dupes.
    """
    output = []
    for rec in sequences:
        dupe_count = int(rec.id.split("|")[5])
        output.append((rec.seq, dupe_count))
    return output


def get_data_path(gene: Path) -> list:
    """Turn the given path of a collapsed file into an equivalent path in the excise folder.

    Args:
    ----
        gene (Path): Gene identifier.
    Returns:
    -------
        list: Computed result for get data path.
    """
    if "hmmfilter" in str(gene):
        excise_path = str(gene).replace("/hmmfilter/", "/excise/")
        if path.exists(excise_path):
            try:
                return [Record(header, seq) for header, seq in parse_fasta(excise_path)]
            except (ValueError, OSError):
                logerr(f"[internal] Failed to parse fasta '{excise_path}' for gene '{gene}'")
                return []

    try:
        return [Record(header, seq) for header, seq in parse_fasta(str(gene))]
    except (ValueError, OSError):
        logerr(f"[internal] Failed to parse fasta for gene '{gene}'")
        return []


def do_internal(
    gene: str,
    consensus_threshold,
    distance_threshold,
    no_dupes,
    minimum_depth,
    minimum_length,
    minimum_overlap,
    existing_fails=set(),
    records=None,
):
    """Compares the candidate sequences to their consensus sequence. If the hamming distance between.

    Args:
    ----
        gene (str): Gene identifier.
        consensus_threshold (Any): Threshold used for consensus threshold.
        distance_threshold (Any): Threshold used for distance threshold.
        no_dupes (Any): Boolean flag controlling whether to dupes.
        minimum_depth (Any): Value for minimum depth.
        minimum_length (Any): Value for minimum length.
        minimum_overlap (Any): Value for minimum overlap.
        existing_fails (Any): Value for existing fails.
    Returns:
    -------
        Any: Tuple containing computed output values.
    """
    failing = set()
    failing_dict = {}
    # load sequences from file, or use in-memory (header, seq) pairs when folded
    raws = get_data_path(gene) if records is None else [Record(h, s) for h, s in records]

    # split sequences into references and candidates
    candidates, references = [], []
    for record in raws:
        if record.id in existing_fails:
            continue

        if record.id[-1] != ".":
            candidates.append(record)
        else:
            references.append(record)

    # if no candidates found, return from function
    if not candidates:
        return candidates, failing, references, failing_dict, ""

    # make consensus sequences, use dupe counts if available
    if no_dupes:
        consensus_func = dumb_consensus
        sequences = [rec.seq for rec in candidates]
    else:
        consensus_func = dumb_consensus_dupe
        sequences = bundle_seqs_and_dupes(candidates)

    consensus = consensus_func(sequences, consensus_threshold, minimum_depth)

    # compare the hamming distance between each candidate and the appropriate slice of the consensus
    # divides by length of the candidate's data region to adjust for length
    for i, candidate in enumerate(candidates):
        # start, stop = find_index_pair(candidate.seq, "-")
        total_distance, total_length = consensus_distance(
            consensus, candidate.seq, minimum_length, minimum_overlap
        )
        if not total_length:
            continue
        distance = total_distance / total_length
        # if the ratio of hamming_distance to length is too high, kick the candidate
        if distance >= distance_threshold:
            failing.add(candidate.id)
            start, stop = find_index_pair(candidate.seq, "-")
            failing_dict[candidate.id] = (
                candidate,
                start,
                stop,
                distance,
                distance_threshold,
            )
            candidates[i] = None
    # failed records are represented by None values, so filter them from candidates
    candidates = [cand for cand in candidates if cand is not None]
    return candidates, failing, references, failing_dict, consensus


def run_internal_records(
    aa_records,
    nt_records,
    consensus_threshold,
    distance_threshold,
    consensus_threshold_nt,
    distance_threshold_nt,
    no_dupes,
    minimum_depth,
    minimum_length,
    minimum_overlap,
):
    """In-memory equivalent of run_internal: take resolve's (header, seq) pairs
    for aa+nt, apply the same consensus-distance kick + aa/nt cross-filter, and
    return the surviving (header, seq) pairs. Also returns the fail dicts +
    consensuses so a caller can emit the same debug logs. No file IO -- lets
    reads_resolve fold this stage in. Mirrors run_internal:247-296 exactly."""
    aa_passing, aa_failing, aa_references, aa_fail_dict, aa_consensus = do_internal(
        None, consensus_threshold, distance_threshold, no_dupes,
        minimum_depth, minimum_length, minimum_overlap, records=aa_records,
    )
    nt_passing, nt_failing, nt_references, nt_fail_dict, nt_consensus = do_internal(
        None, consensus_threshold_nt, distance_threshold_nt, no_dupes,
        minimum_depth, minimum_length, minimum_overlap,
        existing_fails=aa_failing, records=nt_records,
    )
    aa_passing = [rec for rec in aa_passing if rec.id not in nt_failing]
    if not aa_passing:
        return [], [], aa_fail_dict, nt_fail_dict, aa_consensus, nt_consensus
    aa_out = [rec.get_pair() for rec in aa_references + aa_passing]
    nt_out = [rec.get_pair() for rec in nt_references + nt_passing]
    return aa_out, nt_out, aa_fail_dict, nt_fail_dict, aa_consensus, nt_consensus


@log_worker_errors
def run_internal(
    gene: str,
    nt_input: str,
    output_path,
    nt_output_path,
    consensus_threshold,
    distance_threshold,
    consensus_threshold_nt,
    distance_threshold_nt,
    no_dupes,
    compression,
    aa_log_path,
    nt_log_path,
    minimum_depth,
    minimum_length,
    minimum_overlap,
    debug,
):
    """Given a gene, reads the aa file and compares the candidates to their consensus sequence.

    Args:
    ----
        gene (str): Gene identifier.
        nt_input (str): str value for nt input.
        output_path (Any): Output path.
        nt_output_path (Any): Destination path template for nucleotide outputs.
        consensus_threshold (Any): Threshold used for consensus threshold.
        distance_threshold (Any): Threshold used for distance threshold.
        consensus_threshold_nt (Any): Threshold used for consensus threshold nt.
        distance_threshold_nt (Any): Threshold used for distance threshold nt.
        no_dupes (Any): Boolean flag controlling whether to dupes.
        compression (Any): Value for compression.
        aa_log_path (Any): Path to aa log.
        nt_log_path (Any): Path to nt log.
        minimum_depth (Any): Value for minimum depth.
        minimum_length (Any): Value for minimum length.
        minimum_overlap (Any): Value for minimum overlap.
        debug (Any): Debug level.
    Returns:
    -------
        None: None.
    """
    aa_passing, aa_failing, aa_references, aa_fail_dict, aa_consensus = do_internal(
        gene,
        consensus_threshold,
        distance_threshold,
        no_dupes,
        minimum_depth,
        minimum_length,
        minimum_overlap,
    )

    nt_passing, nt_failing, nt_references, nt_fail_dict, nt_consensus = do_internal(
        Path(nt_input, gene.name.replace(".aa.", ".nt.")),
        consensus_threshold_nt,
        distance_threshold_nt,
        no_dupes,
        minimum_depth,
        minimum_length,
        minimum_overlap,
        existing_fails=aa_failing,
    )

    aa_passing = [rec for rec in aa_passing if rec.id not in nt_failing]
    # log_path = Path(log_folder_path, "fail.log")
    if debug:
        if aa_fail_dict:
            with open(aa_log_path, "a+") as f:
                f.write(f"{gene.name}\n")
                for tup in aa_fail_dict.values():
                    candidate, start, stop, distance, threshold = tup
                    f.write(
                        f"{candidate.id}\tstart:{start}\tstop:{stop}\tdistance:{distance}\tthreshold:{threshold}\n"
                    )
                    f.write(f"cand seq:{candidate.seq}\ncons seq:{aa_consensus}\n")
        if nt_fail_dict:
            with open(nt_log_path, "a+") as f:
                f.write(f"{gene.name}\n")
                for tup in nt_fail_dict.values():
                    candidate, start, stop, distance, threshold = tup
                    f.write(
                        f"{candidate.id}\tstart:{start}\tstop:{stop}\tdistance:{distance}\tthreshold:{threshold}\n"
                    )
                    f.write(
                        f"cand seq:{candidate.seq[start:stop]}\ncons seq:{nt_consensus[start:stop]}\n"
                    )

    if not aa_passing:  # if no eligible candidates, don't create the output file
        return

    aa_out = [rec.get_pair() for rec in aa_references + aa_passing]
    nt_out = [rec.get_pair() for rec in nt_references + nt_passing]

    aa_output = Path(output_path, "aa", gene.name)
    write_fasta(
        str(aa_output),
        aa_out,
        compress=compression,
    )
    nt_output = Path(nt_output_path, gene.name.replace(".aa.", ".nt."))
    write_fasta(
        str(nt_output),
        nt_out,
        compress=compression,
    )


def main(args, from_folder):
    """Run the internal entry point.

    Args:
    ----
        args (Any): Parsed command-line arguments.
        from_folder (Any): Directory containing from.
    Returns:
    -------
        bool: True when the operation succeeds or condition is met; otherwise False.
    """
    consensus_threshold = to_percent(args.internal_consensus_threshold, "internal_consensus_threshold")
    distance_threshold = to_percent(args.internal_distance_threshold, "internal_distance_threshold")
    consensus_threshold_nt = to_percent(args.internal_consensus_threshold_nt, "internal_consensus_threshold_nt")
    distance_threshold_nt = to_percent(args.internal_distance_threshold_nt, "internal_distance_threshold_nt")

    folder = args.INPUT
    orthoset_root = Path(run_root(folder, args.orthoset))

    aa_input = Path(orthoset_root, "outlier", from_folder, "aa")
    nt_input = Path(orthoset_root, "outlier", from_folder, "nt")

    file_inputs = [
        gene
        for gene in aa_input.iterdir()
        if ".aa" in gene.suffixes and gene.suffix in ALLOWED_EXTENSIONS
    ]

    output_path = Path(orthoset_root, "outlier", "internal")
    nt_output_path = path.join(output_path, "nt")
    aa_log_path, nt_log_path = folder_check(output_path)
    file_inputs.sort(key=lambda x: x.stat().st_size, reverse=True)
    arguments = []

    for gene in file_inputs:
        arguments.append(
            (
                gene,
                nt_input,
                output_path,
                nt_output_path,
                consensus_threshold,
                distance_threshold,
                consensus_threshold_nt,
                distance_threshold_nt,
                args.no_dupes,
                args.compress,
                aa_log_path,
                nt_log_path,
                args.min_depth,
                args.min_candidate_length,
                args.min_candidate_overlap,
                args.debug,
            ),
        )

    if args.processes <= 1:
        for argument in arguments:
            run_internal(*argument)
    else:
        with Pool(args.processes) as pool:
            pool.starmap(run_internal, arguments, chunksize=1)
    log_step("Done!", elapsed=True)
    return True


if __name__ == "__main__":
    MSG = "Cannot be called directly, please use the module:\nsapphyre internal"
    raise RuntimeError(
        MSG,
    )
