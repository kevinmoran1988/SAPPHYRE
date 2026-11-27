#!/usr/bin/env python
"""Order:
    1. Prepare
    2. Diamond
    3. Hmmsearch
    4. Reporter
Post-processing:
    5. align
    6. FlexCull (optional)
    7. Outlier
    8. Merge
    9. Reconcile.
    10. Finalize
"""
import argparse
import os
from shutil import rmtree, which
import sys

from . import rocky
from . import __version__
from .utils.core import (
    logv, start_log, configure_logging, close_log_file, reset_elapsed,
)
from .utils.worker_pool import close_shared_pool
from .utils.common import get_orthoset, is_genome_by_flag, expand_input_taxa, set_taxa_log, NT_COMPRESSION_DEFAULT, HITS_COMPRESSION_DEFAULT, PARTIAL, stage_outcome

_ITERATE_ARG_EXCLUDE = {"func", "formathelp", "INPUT", "is_genome"}


def _log_cli_history(args):
    """Append the current invocation to ``<run_root>/logs/cli_history.log``
    for every taxa reachable from ``args.INPUT``, where ``<run_root>`` is
    the orthoset/iteration root this run will write into.

    For genome taxa the run root is ``<taxa>/<orthoset>/iteration<N>/``;
    for reads it's ``<taxa>/<orthoset>/``.  Each ``INPUT`` path may be a
    taxa folder directly or a parent containing multiple taxa subfolders
    (detected via the ``sequences/`` marker ``prepare`` writes).  Parent
    inputs without taxa-shaped children yet are skipped; we never write a
    log into the raw input tree.

    ``prepare`` is skipped entirely: it builds the taxa dirs rather than
    running inside them, so it produces no ``cli_history.log`` at all (and this
    pre-stage pass never writes beside the raw-input folder).

    Honours ``--iterate N`` by clamping the iteration index so the log
    lands in the same iteration the pipeline will write to, even when a
    higher iteration<M> already exists on disk.

    Bug-diagnostic trail: lets us see which CLI args (gfm, --no-alt-splice,
    subcommand-specific flags, etc.) were used to produce a given taxa's
    output without having to ask.
    """
    # prepare builds the taxa dirs rather than running in them, so it produces
    # no cli_history.log; skip it here so we never write beside the raw input.
    if getattr(args, "no_cli_history", False):
        return
    inputs = getattr(args, "INPUT", None)
    if inputs is None:
        return
    if isinstance(inputs, str):
        inputs = [inputs]
    cmdline = " ".join([os.path.basename(sys.argv[0])] + sys.argv[1:])

    orthoset = getattr(args, "orthoset", None)
    iterate_target = getattr(args, "iterate", 0) or 0
    if orthoset and iterate_target > 0:
        # auto.main sets this cap too, but it runs after us; apply early
        # so run_root resolves to the iteration this invocation targets.
        from .utils.common import set_iteration_target_cap
        set_iteration_target_cap(iterate_target)

    def _is_taxa_dir(d):
        return os.path.isdir(os.path.join(d, "sequences"))

    def _log_dir_for_taxa(taxa):
        if orthoset:
            try:
                from .utils.common import run_root
                return os.path.join(run_root(taxa, orthoset), "logs")
            except Exception:
                pass
        return os.path.join(taxa, "logs")

    targets = []  # taxa dirs to log into
    for inp in inputs:
        if not isinstance(inp, str) or not os.path.isdir(inp):
            continue
        if _is_taxa_dir(inp):
            targets.append(inp)
            continue
        try:
            for entry in os.listdir(inp):
                child = os.path.join(inp, entry)
                if _is_taxa_dir(child):
                    targets.append(child)
        except OSError:
            pass

    for target in targets:
        log_dir = _log_dir_for_taxa(target)
        # Don't create a tree here; a bad --orthoset would leave empty dirs.
        if not os.path.isdir(os.path.dirname(log_dir)):
            continue
        try:
            os.makedirs(log_dir, exist_ok=True)
            with open(os.path.join(log_dir, "cli_history.log"), "a") as fh:
                fh.write(f"{cmdline}\n")
        except OSError:
            pass


def _show_format_help(args, add_blank_line=False):
    """Print command format help, optionally with a leading blank line.

    Args:
    ----
        args (Any): Parsed command-line arguments.
        add_blank_line (Any): Value for add blank line.
    Returns:
    -------
        None: None.
    """
    if add_blank_line:
        print()
    print(args.formathelp())


def _run_by_input_type(args, genome_runner, reads_runner):
    """Run by input type.

    Args:
    ----
        args (Any): Parsed command-line arguments.
        genome_runner (Any): Value for genome runner.
        reads_runner (Any): Value for reads runner.
    Returns:
    -------
        None: None.
    """
    attempted = failed = 0
    for current_args, is_genome in iterate_args_per_input(args):
        attempted += 1
        runner = genome_runner if is_genome else reads_runner
        if not runner(current_args):
            _show_format_help(args)
            failed += 1
    return stage_outcome(attempted, failed)


def iterate_args_per_input(args):
    """Iterate arguments per input.

    Args:
    ----
        args (Any): Parsed command-line arguments.
    Returns:
    -------
        Generator: Generator of processed results.
    """
    base = {k: v for k, v in vars(args).items() if k not in _ITERATE_ARG_EXCLUDE}
    for path in expand_input_taxa(args.INPUT):
        if not os.path.exists(path):
            logv(f"Path does not exist: {path}, skipping.\n", level=0)
            continue

        is_genome = is_genome_by_flag(path)

        # Taxa boundary: stage mains report `elapsed` as their own runtime,
        # so rebase it here or every taxa after the first reads as the sum of
        # the ones before it.
        reset_elapsed()
        set_taxa_log(path, args)

        yield argparse.Namespace(
            **{**base, "INPUT": path, "is_genome": is_genome}
        ), is_genome


class CaseInsensitiveArgumentParser(argparse.ArgumentParser):
    def _parse_known_args(self, arg_strings, *args, **kwargs):
        # Iterate through the subparsers to find the command
        """Register CLI arguments for  parse known.

        Args:
        ----
            arg_strings (Any): Raw argument strings to parse.
            *args (Any): Additional positional arguments for `args`.
            **kwargs (Any): Additional keyword arguments for `kwargs`.
        Returns:
        -------
            Any: Computed result for  parse known args.
        """
        lower_arg_string = list(map(str.lower, arg_strings))
        functions = []
        for action in self._actions:
            if isinstance(action, argparse._SubParsersAction):
                functions = action.choices.keys()
                break

        for arg in lower_arg_string:
            for subparser in functions:
                # Check if the command matches the argument string (case-insensitive)
                if subparser.lower() == arg:
                    # Replace the argument string with the command (case-sensitive)
                    arg_strings[lower_arg_string.index(subparser.lower())] = subparser
                    # Only replace first and only instance of command
                    return super()._parse_known_args(arg_strings, *args, **kwargs)

        return super()._parse_known_args(arg_strings, *args, **kwargs)


def subcmd_prepare(subparsers):
    """Register the prepare subcommand parser.

    Args:
    ----
        subparsers (Any): Subparser collection returned by `argparse.ArgumentParser.add_subparsers()`.
    Returns:
    -------
        None: None.
    """
    par = subparsers.add_parser(
        "prepare",
        help="Loads nucleotide sequence files (.fa, .fas, .fasta, .fq, .fastq, *.gz) into a rocksdb database. ",
        # "Unique nucleotide sequences stored, with duplicates recorded for later use. "
    )
    par.add_argument("INPUT", help="Path to input directory", action="store")
    prepare_args(par)
    par.set_defaults(func=prepare, formathelp=par.format_help, no_cli_history=True)


def prepare_args(par):
    """Register CLI arguments for prepare.

    Args:
    ----
        par (Any): Argument parser instance to configure.
    Returns:
    -------
        None: None.
    """
    # common args
    par.add_argument(
        "-it",
        "--input-type",
        default="detect",
        choices=["detect", "reads", "genomic"],
        type=str,
        help="Input dataset type",
    )
    par.add_argument(
        "-msl",
        "-ml",  # older spelling, kept so existing prepare commands still run
        "--min-seq-length",
        default=90,
        type=int,
        help="Minimum length of an input sequence. Same flag as auto's -msl. {DEFAULT: 90}",
    )
    par.add_argument(
        "-k",
        "--keep-prepared",
        action="store_true",
        help="Outputs a fasta file containing unique sequences into the output taxa directory.",
    )
    par.add_argument(
        "-nr",
        "--no-rename",
        action="store_true",
        default=False,
        help="Don't rename headers. Warning: likely will cause the pipeline to break! {DEFAULT: off}",
    )
    par.add_argument(
        "-out",
        "--out",
        type=str,
        default="datasets",
        help="Output directory for processed inputs.",
    )
    par.add_argument(
        "-ovw",
        "--overwrite",
        action="store_true",
        help="Force re-build of existing sequences DB.",
    )
    par.add_argument(
        "-nrf",
        "--no-repeat-filter",
        action="store_true",
        help="Keep tandem-repeat sequences. They are dropped by default: "
        "microsatellites and satellite DNA that align poorly and add noise.",
    )
    par.add_argument(
        "-nrep",
        "--no-reports",
        action="store_true",
        help="Skip the browsable HTML report. The JSON one is always written "
        "for read input.",
    )
    par.add_argument(
        "-ntr",
        "--no-trim",
        action="store_true",
        help="Disable adapter trimming and quality filtering of reads. "
        "Trimming is on by default and never runs on genomic input.",
    )
    par.add_argument(
        "-kdb",
        "--kraken-db",
        type=str,
        default=None,
        help="Kraken2 database directory. When set, every prepared read taxon is classified in one Kraken2 pass after "
        "insertion and reads under --kraken-taxa are removed from its sequences db. Genomes are skipped. {DEFAULT: off}",
    )
    par.add_argument(
        "--kraken-confidence",
        type=float,
        default=0.1,
        help="Kraken2 confidence threshold. {DEFAULT: 0.1}",
    )
    par.add_argument(
        "--kraken-taxa",
        type=lambda s: [int(taxid) for taxid in s.split(",")],
        default=[2, 2157, 10239, 4751, 9606],
        help="Comma-separated NCBI taxids whose reads are dropped, descendants included. {DEFAULT: 2,2157,10239,4751,9606 = Bacteria, Archaea, Viruses, Fungi, human}",
    )
    par.add_argument(
        "--kraken-bin",
        type=str,
        default="kraken2",
        help="Kraken2 executable. {DEFAULT: kraken2 on PATH}",
    )
    par.add_argument(
        "--kraken-vertebrate",
        action="store_true",
        help="Ingroup is vertebrate: human (9606) reads are kept. The standard Kraken2 databases hold no vertebrate genome but human, so vertebrate ingroup reads land on human. {DEFAULT: off}",
    )
    par.add_argument(
        "--kraken-chunk-size",
        type=float,
        default=None,
        help="Load the Kraken2 table this many GB at a time; calls are unchanged and all reads are held in memory. "
        "Needs a Kraken2 build with --chunk-size (see --kraken-bin). {DEFAULT: off, full table}",
    )


def prepare(args):
    """Run the prepare stage and show format help on failure.

    Args:
    ----
        args (Any): Parsed command-line arguments.
    Returns:
    -------
        None: None.
    """
    from .utils import prepare

    if not prepare.main(args):
        _show_format_help(args, add_blank_line=True)
        return False


def subcmd_diamond(subparsers):
    """Register the diamond subcommand parser.

    Args:
    ----
        subparsers (Any): Subparser collection returned by `argparse.ArgumentParser.add_subparsers()`.
    Returns:
    -------
        None: None.
    """
    par = subparsers.add_parser(
        "diamond",
        help="Uses Diamond to score sequences against a reference orthoset.",
    )
    par.add_argument(
        "INPUT",
        help="Path to input directory",
        action="extend",
        nargs="+",
    )
    diamond_args(par)
    par.set_defaults(func=diamond, formathelp=par.format_help, needs_orthoset=True)


def diamond_args(par):
    """Register CLI arguments for diamond.

    Args:
    ----
        par (Any): Argument parser instance to configure.
    Returns:
    -------
        None: None.
    """
    par.add_argument(
        "-ovw",
        "--overwrite",
        action="store_true",
        help="Overwrites existing diamond.tsv.",
    )
    par.add_argument(
        "-alm",
        "--align-method",
        choices=["clustal", "mafft", "famsa"],
        default="famsa",
        help="Alignment method. {DEFAULT: famsa}",
    )
    par.add_argument(
        "-ot",
        "--regen-top",
        action="store_true",
        help="Regenerate top reference alignment files.",
    )
    par.add_argument(
        "--top-ref-cache",
        type=str,
        default=None,
        help="Folder of top reference alignments shared between runs. An identical reference set is aligned once and reused. {DEFAULT: off}",
    )
    par.add_argument(
        "-s",
        "--sensitivity",
        choices=["fast", "sensitive", "mid", "more", "very", "ultra"],
        default="more",
        help="Diamond sensitivity. {DEFAULT: more}",
    )
    par.add_argument(
        "-mo",
        "--min-orf",
        type=int,
        default=30,
        help="Shortest open reading frame, in amino acids, that Diamond searches. A read "
        "shorter than three times this is never searched, so lower it together with "
        "prepare's --min-seq-length for short-insert libraries. {DEFAULT: 30}",
    )
    par.add_argument(
        "-he",
        "--hit-evalue",
        type=int,
        default=4,
        help="Hit evalue threshold applied during hit processing. GFM allows hits that fail this threshold to pass as long as they don't fail diamond threshold. {DEFAULT: 4}",
    )
    par.add_argument(
        "--trim-diamond-cache",
        action="store_true",
        default=False,
        help="Rewrite a cached Diamond TSV that still carries the unused sstart/send/scovhsp columns. Reclaims ~3%% of the file; the parse skips them either way. {DEFAULT: off}",
    )
    par.add_argument(
        "-de",
        "--diamond-evalue",
        type=int,
        default=4,
        help="Strict maximum evalue threshold. Applied to dataframe prior to processing. {DEFAULT: 4}",
    )
    par.add_argument(
        "-top",
        "--top",
        type=int,
        default=20,
        help="Diamond will record hits within the set percentage of the top hit for a sequence. {DEFAULT: 20}",
    )
    par.add_argument(
        "-tmax",
        "--top-ref-max",
        type=int,
        default=10,
        help="Maximum number of reference taxa retained per gene, taking the most-common taxa first. Counts taxa, not sequences. {DEFAULT: 10}",
    )
    par.add_argument(
        "-tlimit",
        "--top-ref-limit",
        type=int,
        default=500,
        help="During the top-ref-min fallback, drop the gene entirely once it reaches this many references. {DEFAULT: 500}",
    )
    par.add_argument(
        "-tmin",
        "--top-ref-min",
        type=int,
        default=5,
        help="Minimum reference sequences per gene; if the top-ref-max selection yields fewer, fall back to taking all references. {DEFAULT: 5}",
    )
    par.add_argument(
        "-kdb",
        "--kraken-db",
        type=str,
        default=None,
        help="Kraken2 database directory. When set, reads with a Diamond hit are classified with Kraken2 and those under --kraken-taxa are dropped. Read input only. {DEFAULT: off}",
    )
    par.add_argument(
        "--kraken-confidence",
        type=float,
        default=0.1,
        help="Kraken2 confidence threshold. {DEFAULT: 0.1}",
    )
    par.add_argument(
        "--kraken-taxa",
        type=lambda s: [int(taxid) for taxid in s.split(",")],
        default=[2, 2157, 10239, 4751, 9606],
        help="Comma-separated NCBI taxids whose reads are dropped, descendants included. {DEFAULT: 2,2157,10239,4751,9606 = Bacteria, Archaea, Viruses, Fungi, human}",
    )
    par.add_argument(
        "--kraken-bin",
        type=str,
        default="kraken2",
        help="Kraken2 executable. {DEFAULT: kraken2 on PATH}",
    )
    par.add_argument(
        "--kraken-vertebrate",
        action="store_true",
        help="Ingroup is vertebrate: human (9606) reads are kept. The standard Kraken2 databases hold no vertebrate genome but human, so vertebrate ingroup reads land on human. {DEFAULT: off}",
    )


def diamond(args):
    """Dispatch DIAMOND processing by input type.

    Args:
    ----
        args (Any): Parsed command-line arguments.
    Returns:
    -------
        None: None.
    """
    from .genomic import diamond as genome_diamond
    from .reads import diamond as reads_diamond

    return _run_by_input_type(args, genome_diamond.main, reads_diamond.main)


def subcmd_reporter(subparsers):
    """Register the reporter subcommand parser.

    Args:
    ----
        subparsers (Any): Subparser collection returned by `argparse.ArgumentParser.add_subparsers()`.
    Returns:
    -------
        None: None.
    """
    par = subparsers.add_parser(
        "reporter",
        help="Trims sequence to mapped region. Produces AA and NT output.",
    )
    par.add_argument(
        "INPUT",
        help="Path to input directory",
        action="extend",
        nargs="+",
    )
    reporter_args(par)
    par.set_defaults(func=reporter, formathelp=par.format_help, needs_orthoset=True)


def reporter_args(par):
    """Register CLI arguments for reporter.

    Args:
    ----
        par (Any): Argument parser instance to configure.
    Returns:
    -------
        None: None.
    """
    par.add_argument(
        "-bp",
        "--min-bp",
        type=int,
        default=30,
        help="Minimum nucleotides required after trim to retain a sequence. "
        "{DEFAULT: 30}",
    )
    par.add_argument(
        "-w",
        "--whitelist",
        type=str,
        default=None,
        help="Path to a txt file containing target genes for output. Outputs all genes if not specified.",
    )
    par.add_argument(
        "-b",
        "--blacklist",
        type=str,
        default=None,
        help="Path to a txt file containing genes to blacklist.",
    )
    par.add_argument(
        "-k",
        "--keep-output",
        action="store_true",
        default=False,
        help="Stops reporter from overwriting output.",
    )
    par.add_argument(
        "--no-multi-overlap-filter",
        dest="disable_multi_overlap_filter",
        action="store_true",
        help="Disable multi overlap filtering in reporter.",
    )
    par.add_argument(
        "--no-internal-overlap-filter",
        dest="disable_internal_overlap_filter",
        action="store_true",
        help="Disable internal overlap filtering in reporter.",
    )
    par.add_argument(
        "--no-gff-overlap-filter",
        dest="disable_gff_overlap_filter",
        action="store_true",
        help="Disable GFF overlap filtering in reporter.",
    )
    par.add_argument(
        "--skip-recluster",
        dest="skip_recluster",
        action="store_true",
        help="Skip reclustering stage in reporter.",
    )
    par.add_argument(
        "--skip-merge",
        dest="skip_merge",
        action="store_true",
        help="Skip hit merging in reporter (both initial and post-recluster).",
    )


def subcmd_hmmsearch(subparsers):
    """Register the hmmsearch subcommand parser.

    Args:
    ----
        subparsers (Any): Subparser collection returned by `argparse.ArgumentParser.add_subparsers()`.
    Returns:
    -------
        None: None.
    """
    par = subparsers.add_parser(
        "hmmsearch",
        help="Scores Diamond hits against a profile built from top references.",
    )
    par.add_argument(
        "INPUT",
        help="Path to input directory",
        action="extend",
        nargs="+",
    )
    hmmsearch_args(par)
    par.set_defaults(func=hmmsearch, formathelp=par.format_help, needs_orthoset=True)


def hmmsearch_args(par):
    """Register CLI arguments for hmmsearch.

    Args:
    ----
        par (Any): Argument parser instance to configure.
    Returns:
    -------
        None: None.
    """
    par.add_argument(
        "--mode",
        choices=["normal", "exhaustive", "global_windows"],
        default="normal",
        help="Genome hmmsearch mode only. {DEFAULT: normal}",
    )
    par.add_argument(
        "-ovw",
        "--overwrite",
        action="store_true",
        help="Overwrite existing files.",
    )
    par.add_argument(
        "-sr",
        "--skip-recluster",
        action="store_true",
        help="Skip reclustering hits.",
    )
    par.add_argument(
        "--full",
        action="store_true",
        help="Pass the full parent sequence to hmmsearch.",
    )
    par.add_argument(
        "-fr",
        "--force-rescue",
        action="store_true",
        help="Force rescue all diamond hits with no passing profile hits.",
    )
    par.add_argument(
        "-et",
        "--evalue-threshold",
        type=int,
        default=5,
        help="Magnitude evalue threshold for rescue. Genome only! {DEFAULT: 5}",
    )
    par.add_argument(
        "-bmo",
        "--bath-min-orf",
        type=int,
        default=20,
        help="Shortest open reading frame, in amino acids, that bathsearch searches (its -l). Reads "
        "only. Lower it with prepare's --min-seq-length and diamond's --min-orf for short-insert "
        "libraries. {DEFAULT: 20}",
    )
    par.add_argument(
        "-cd",
        "--cluster-max-distance",
        type=int,
        default=argparse.SUPPRESS,
        help="Node-ID distance used for the rescued-hit proximity check. Shares "
        "its value with the global --cluster-max-distance, which it overrides "
        "for this run. {DEFAULT: the global --cluster-max-distance, 200}",
    )
    par.add_argument(
        "-t",
        "--table",
        type=int,
        default=argparse.SUPPRESS,
        help="NCBI translation table ID. Overrides the global --table for this "
        "run. {DEFAULT: the global --table, 1}",
    )
    par.add_argument(
        "--max-intron-bp",
        type=int,
        default=50000,
        help="Max bp distance to merge Diamond hits into one locus. {DEFAULT: 50000}",
    )
    par.add_argument(
        "--flank-bp",
        type=int,
        default=20000,
        help="Bp to extend beyond outermost hits in each direction when expanding a locus. {DEFAULT: 20000}",
    )
    par.add_argument(
        "--max-loci-per-gene",
        type=int,
        default=5,
        help="Cap on candidate loci per gene (ranked by Diamond score). {DEFAULT: 5}",
    )


def hmmsearch(args):
    """Dispatch hmmsearch processing by input type.

    Args:
    ----
        args (Any): Parsed command-line arguments.
    Returns:
    -------
        None: None.
    """
    from .hmmsearch import main as hmm_main
    from .hmmsearch import reads as reads_hmmsearch

    return _run_by_input_type(args, hmm_main, reads_hmmsearch.main)


def reporter(args):
    """Run reporter per input and manage orthoset database pointers.

    Args:
    ----
        args (Any): Parsed command-line arguments.
    Returns:
    -------
        None: None.
    """
    from .genomic import reporter as genome_reporter
    from .reads import reporter as reads_reporter

    current_orthoset = ""
    attempted = failed = 0
    for this_reporter_args, is_genome in iterate_args_per_input(args):
        attempted += 1
        orthoset_path = get_orthoset(
            args.orthoset_input, args.orthoset, this_reporter_args.INPUT
        )

        if orthoset_path != current_orthoset:
            if rocky.get_pointer("rocks_orthoset_db"):
                rocky.close_pointer("rocks_orthoset_db")

            rocky.create_pointer(
                "rocks_orthoset_db",
                os.path.join(orthoset_path, "rocksdb"),
                read_only=True,
            )
            current_orthoset = orthoset_path

        if is_genome:
            if not genome_reporter.main(this_reporter_args):
                _show_format_help(args)
                failed += 1
        else:
            if not reads_reporter.main(this_reporter_args):
                _show_format_help(args)
                failed += 1

    if rocky.get_pointer("rocks_orthoset_db"):
        rocky.close_pointer("rocks_orthoset_db")
    return stage_outcome(attempted, failed)


def subcmd_outlier(subparsers):
    """Register the outlier subcommand parser.

    Args:
    ----
        subparsers (Any): Subparser collection returned by `argparse.ArgumentParser.add_subparsers()`.
    Returns:
    -------
        None: None.
    """
    par = subparsers.add_parser(
        "outlier",
        help="Bundled scripts used to remove outlier sequences from aligned MSAs prior to contig creation.",
    )
    par.add_argument("INPUT", help="Path to taxa", action="extend", nargs="+")
    outlier_args(par)
    par.set_defaults(func=outlier, formathelp=par.format_help, needs_orthoset=True)


def outlier_args(par):
    # General arguments
    """Register CLI arguments for outlier.

    Args:
    ----
        par (Any): Argument parser instance to configure.
    Returns:
    -------
        None: None.
    """
    general_args = par.add_argument_group("General arguments")
    general_args.add_argument(
        "-s",
        "--solo",
        choices=[
            "blosum",
            "resolve",
            "exonfill",
            "clusters",
            "assembly",
            "internal",
            "recover",
        ],
        help="Run a specific outlier submodule.",
    )
    general_args.add_argument(
        "-nd",
        "--no-dupes",
        action="store_true",
        help="Disable usage of duplicate counts in consensus generation. (Excluding Read Assembly)",
    )

    # Blosum-specific arguments
    blosum_args = par.add_argument_group("Blosum-specific arguments")
    blosum_args.add_argument(
        "-sb",
        "--skip-blosum",
        action="store_true",
        help="Skip blosum outlier removal. DEBUG",
    )
    blosum_args.add_argument(
        "-fb",
        "--force-blosum",
        action="store_true",
        help="Force blosum outlier removal to run regardless of gene finding mode.",
    )
    blosum_args.add_argument(
        "-ccp",
        "--col-cull-percent",
        type=float,
        default=0.33,
        help="Min percent data to keep column in Blosum. {DEFAULT: 0.33}",
    )
    blosum_args.add_argument(
        "-refcp",
        "--ref-gap-percent",
        type=float,
        default=0.5,
        help="Min non-gap percent in reference sequence. {DEFAULT: 0.5}",
    )
    blosum_args.add_argument(
        "-refmp",
        "--ref-min-percent",
        type=float,
        default=0.33,
        help="Min percent references required post-kick. {DEFAULT: 0.33}",
    )
    blosum_args.add_argument(
        "-imp",
        "--index-group-min-aa",
        "--index-group-min-bp",
        dest="index_group_min_bp",
        type=int,
        default=10,
        help="Minimum non-gap amino acids for an index group after column "
        "cull. {DEFAULT: 10}",
    )
    blosum_args.add_argument(
        "-rpc",
        "--rescue-passing-cluster",
        type=float,
        default=0.4,
        help="Min percent of passing candidates in a cluster to rescue kicked sequences. Genome only! {DEFAULT: 0.4}",
    )
    blosum_args.add_argument(
        "-rcp",
        "--rescue-consensus-percent",
        type=float,
        default=0.8,
        help="Min percent of matching columns of a sequence to the candidate consensus to rescue. {DEFAULT: 0.8}",
    )
    blosum_args.add_argument(
        "-thr",
        "--threshold",
        type=float,
        default=200,
        help="IQR multiplier, as a percent, for the blosum outlier upper bound. 200 = 2x IQR. Only used when the fence can't be calibrated. {DEFAULT: 200}",
    )
    blosum_args.add_argument(
        "-ck",
        "--calibration-k",
        type=float,
        default=3.0,
        help="Robust deviations of slack allowed above a taxon's calibrated "
        "blosum distance. Lower is stricter. {DEFAULT: 3.0}",
    )
    blosum_args.add_argument(
        "-tct",
        "--true-cluster-threshold",
        type=int,
        default=100,
        help="Largest distance between two IDs to be considered in the same cluster. {DEFAULT: 100}",
    )

    # Cluster-specific arguments
    cluster_args = par.add_argument_group("Cluster-specific arguments - Genome only!")
    cluster_args.add_argument(
        "-cor",
        "--cluster-overlap-requirement",
        type=float,
        default=0.5,
        help="Overlap requirement to compare clusters. {DEFAULT: 0.5}",
    )

    # resolve-specific arguments
    resolve_args = par.add_argument_group("resolve-specific arguments")
    resolve_args.add_argument(
        "-ec",
        "--resolve-consensus",
        type=float,
        default=0.75,
        help="Consensus threshold for assembly and resolve. {DEFAULT: 0.75}",
    )
    resolve_args.add_argument(
        "-ema",
        "--resolve-min-ambig",
        type=int,
        default=7,
        help="Min ambiguous characters for region assembly. {DEFAULT: 7}",
    )
    resolve_args.add_argument(
        "-ero",
        "--resolve-region-overlap",
        default=0.25,
        type=float,
        help="Min overlap percent between sequences and ambiguous regions. {DEFAULT: 0.25}",
    )
    resolve_args.add_argument(
        "-ud",
        "--use-dupes",
        action="store_true",
        help="Use duplicate counts in resolve (reads only).",
    )
    resolve_args.add_argument(
        "-er",
        "--enable-recover",
        action="store_true",
        help="Run the recover step inside resolve (reads only). Off by default.",
    )
    # Internal-specific arguments
    internal_args = par.add_argument_group("Internal-specific arguments - Reads only!")
    internal_args.add_argument(
        "-md",
        "--min-depth",
        type=int,
        default=5,
        help="Min depth for consensus character. {DEFAULT: 5}",
    )
    internal_args.add_argument(
        "-mcl",
        "--min-candidate-length",
        type=int,
        default=5,
        help="Min length of candidate region for comparison. {DEFAULT: 5}",
    )
    internal_args.add_argument(
        "-mco",
        "--min-candidate-overlap",
        type=int,
        default=5,
        help="Min overlap for distance check between candidate region and consensus. {DEFAULT: 5}",
    )
    internal_args.add_argument(
        "-ict",
        "--internal-consensus-threshold",
        type=float,
        default=0.67,
        help="Min ratio for consensus character selection. {DEFAULT: 0.67}",
    )
    internal_args.add_argument(
        "-idt",
        "--internal-distance-threshold",
        type=float,
        default=0.075,
        help="Max ratio of distance/length for candidate and consensus. {DEFAULT: 0.075}",
    )
    internal_args.add_argument(
        "-ictn",
        "--internal-consensus-threshold-nt",
        type=float,
        default=0.65,
        help="Min ratio for nt consensus character selection. {DEFAULT: 0.65}",
    )
    internal_args.add_argument(
        "-idtn",
        "--internal-distance-threshold-nt",
        type=float,
        default=0.075,
        help="Max ratio of distance/length for nt candidate and consensus. {DEFAULT: 0.075}",
    )


def outlier(argsobj):
    """Run outlier processing and show format help on failure.

    Args:
    ----
        argsobj (Any): Parsed command-line arguments.
    Returns:
    -------
        None: None.
    """
    from . import outlier

    outlier.warn_recover_without_blosum(argsobj)
    if not outlier.main(argsobj):
        _show_format_help(argsobj, add_blank_line=True)
        return False


def subcmd_Merge(subparsers):
    """Register the Merge subcommand parser.

    Args:
    ----
        subparsers (Any): Subparser collection returned by `argparse.ArgumentParser.add_subparsers()`.
    Returns:
    -------
        None: None.
    """
    par = subparsers.add_parser(
        "merge",
        help="Generates contigs from overlapping reads using a candidate consensus.",
    )
    par.add_argument(
        "INPUT",
        help="Path to input directory",
        action="extend",
        nargs="+",
    )
    merge_args(par)
    par.set_defaults(func=Merge, formathelp=par.format_help, needs_orthoset=True)


def merge_args(
    par, second_run_default=False, ignore_overlap_default=False, skip_second_run=False
):
    """Register CLI arguments for merge.

    Args:
    ----
        par (Any): Argument parser instance to configure.
        second_run_default (Any): Value for second run default.
        ignore_overlap_default (Any): Value for ignore overlap default.
        skip_second_run (Any): Boolean flag controlling whether to second run.
    Returns:
    -------
        None: None.
    """
    if not skip_second_run:
        par.add_argument(
            "-sr",
            "--second-run",
            action="store_true" if second_run_default == False else "store_false",
            default=second_run_default,
            help=("Disable" if second_run_default else "Enable") + " second run logic.",
        )
    else:
        # Subcommands like `reconcile` skip the CLI flag but still need
        # `args.second_run` populated so merge.main and the Merge wrapper
        # can branch on it without an AttributeError.
        par.set_defaults(second_run=second_run_default)
    par.add_argument(
        "-io",
        "--ignore-overlap-chunks",
        action="store_true" if ignore_overlap_default == False else "store_false",
        default=ignore_overlap_default,
        help=("Disperse candidates into overlap groups instead of merging all "
              "candidates for a reference taxon."
              if ignore_overlap_default else
              "Ignore overlapping chunks and merge all candidates for a "
              "reference taxon."),
    )

    par.add_argument(
        "-clo",
        "--cluster-log-output",
        type=str,
        default=None,
        help="Path to cluster log output file.",
    )
    par.add_argument(
        "-cmc",
        "--cluster-min-coverage",
        type=float,
        default=0.5,
        help="Minimum coverage required for a cluster to be processed in the merge. Genome only! {DEFAULT: 0.5}",
    )
    par.add_argument(
        "-min",
        "--min-count",
        type=int,
        default=0,
        help="Minimum nodes (dupes inclusive) required in a contig sequence. {DEFAULT: 0}",
    )
    par.add_argument(
        "-sm",
        "--special-merge",
        action="store_true",
        help="Group candidates into non-overlapping chunks instead of dispersing them into overlap groups. Takes precedence over --ignore-overlap-chunks.",
        default=False,
    )
    par.add_argument(
        "-m",
        "--majority",
        type=float,
        default=0.75,
        help="Percentage for majority ruling. {DEFAULT: 0.75}",
    )
    par.add_argument(
        "-ct",
        "--consensus-threshold",
        type=float,
        default=0.75,
        help="Consensus Merge threshold. {DEFAULT: 0.75}",
    )
    par.add_argument(
        "-mc",
        "--majority-count",
        type=int,
        default=4,
        help="Minimum present candidates to trigger majority. {DEFAULT: 4}",
    )
    par.add_argument(
        "--no-rowend-fix",
        action="store_true",
        default=False,
        help="Reads mode: turn off the row-end fix (intron bases at row ends removed or masked, single-read edge bases "
             "that disagree with the reads masked).",
    )
    par.add_argument(
        "--no-nfill",
        action="store_true",
        default=False,
        help="Reconcile: turn off filling masked N bases from another row's matching codon.",
    )


def Merge(args):
    """Run merge or consensus-merge depending on second-run mode.

    Args:
    ----
        args (Any): Parsed command-line arguments.
    Returns:
    -------
        None: None.
    """
    if args.second_run:
        from . import merge
    else:
        from . import consensus_merge as merge

    result = merge.main(args)
    if not result:
        print()
        print(args.formathelp())
    return result


def subcmd_Combine(subparsers):
    """Register the Combine subcommand parser.

    Args:
    ----
        subparsers (Any): Subparser collection returned by `argparse.ArgumentParser.add_subparsers()`.
    Returns:
    -------
        None: None.
    """
    dsc = (
        "Initial Multi-taxa MSA Construction: Merges AA and NT data files across "
        "multiple taxa into a single AA and NT pair per gene."
    )
    par = subparsers.add_parser("combine", help=dsc, description=dsc)
    par.add_argument("INPUT", help="Paths of directories.", action="extend", nargs="+")
    combine_args(par)
    par.set_defaults(func=Combine, formathelp=par.format_help)


def combine_args(par):
    """Register CLI arguments for combine.

    Args:
    ----
        par (Any): Argument parser instance to configure.
    Returns:
    -------
        None: None.
    """
    par.add_argument(
        "-out",
        "--output-directory",
        type=str,
        required=True,
        help="Target directory for merged output. (Example: MergedGenes)",
    )
    par.add_argument(
        "-b",
        "--blacklist",
        type=str,
        default=None,
        help="Path to blacklist file.",
    )
    par.add_argument(
        "-it",
        "--iteration",
        type=int,
        default=None,
        help=(
            "For genome inputs, which iteration<N> folder to pull from. "
            "Applied to every INPUT. Omit to auto-pick the highest "
            "iteration available in each genome's folder."
        ),
    )


def Combine(args):
    """Run combine and show format help on failure.

    Args:
    ----
        args (Any): Parsed command-line arguments.
    Returns:
    -------
        None: None.
    """
    from . import combine

    if not combine.main(args):
        print()
        print(args.formathelp())
        return False


def subcmd_align(subparsers):
    """Register the align subcommand parser.

    Args:
    ----
        subparsers (Any): Subparser collection returned by `argparse.ArgumentParser.add_subparsers()`.
    Returns:
    -------
        None: None.
    """
    par = subparsers.add_parser(
        "align",
        help="Aligns AA sequences against existing reference alignment.",
    )
    par.add_argument(
        "INPUT",
        help="Path to input directory",
        action="extend",
        nargs="+",
    )
    align_args(par)
    par.add_argument(
        "-sr",
        "--second-run",
        action="store_true",
        help="Align a combine output folder the way reconcile does: flat aa/nt input, "
        "references realigned.",
    )
    par.set_defaults(func=align, formathelp=par.format_help, needs_orthoset=True)


def align_args(par, realign_default=False):
    """Register CLI arguments for align.

    Args:
    ----
        par (Any): Argument parser instance to configure.
        realign_default (bool): Default value for --realign flag.
    Returns:
    -------
        None: None.
    """
    if realign_default:
        # store_true over a True default is unreachable, so expose the off
        # switch instead and keep args.realign populated either way.
        par.add_argument(
            "--no-realign",
            dest="realign",
            action="store_false",
            default=True,
            help="Skip realignment of references with FAMSA (on by default here).",
        )
    else:
        par.add_argument(
            "--realign",
            action="store_true",
            default=False,
            help="Force realignment of references with FAMSA.",
        )
    par.add_argument(
        "--famsa-threads",
        dest="famsa_threads",
        type=int,
        default=1,
        help="Number of threads for FAMSA reference alignment. {DEFAULT: 1}",
    )
    par.add_argument(
        "-ovw",
        "--overwrite",
        action="store_true",
        help="No effect: align always overwrites. Kept so existing commands still parse.",
    )
    par.add_argument(
        "--no-column-cull",
        dest="disable_column_cull",
        action="store_true",
        help="Disable silent column culling in aligner output.",
    )


def align(args):
    """Align sequences.

    Args:
    ----
        args (Any): Parsed command-line arguments.
    Returns:
    -------
        None: None.
    """
    from .aligner import main

    attempted = failed = 0
    for this_align_args, is_genome in iterate_args_per_input(args):
        attempted += 1
        if args.second_run:
            # The call reconcile makes on its combine output.
            this_align_args.realign = True
            passed = main(this_align_args, False, True)
        else:
            passed = main(this_align_args, is_genome, False)
        if not passed:
            print(args.formathelp())
            failed += 1
    return stage_outcome(attempted, failed)


def subcmd_flexcull(subparsers):
    """Register the flexcull subcommand parser.

    Args:
    ----
        subparsers (Any): Subparser collection returned by `argparse.ArgumentParser.add_subparsers()`.
    Returns:
    -------
        None: None.
    """
    par = subparsers.add_parser(
        "flexcull",
        help="Adaptive trimming algorithm that trims the start and end of "
        "candidate reads.",
    )
    par.add_argument(
        "INPUT",
        help="Path to input directory",
        action="extend",
        nargs="+",
    )
    flexcull_args(par)
    par.set_defaults(func=flexcull, formathelp=par.format_help, needs_orthoset=True)


def flexcull_args(par):
    """Register CLI arguments for flexcull.

    Args:
    ----
        par (Any): Argument parser instance to configure.
    Returns:
    -------
        None: None.
    """
    par.add_argument(
        "-out",
        "--output",
        type=str,
        default="trimmed",
        help="Output Directory.",
    )
    par.add_argument(
        "-bmp",
        "--blosum-max-percent",
        type=float,
        default=0.4,
        help="Maximum percentage of blosum matches allowed in a matching window. {DEFAULT: 0.4}",
    )
    par.add_argument(
        "-bs",
        "--blosum-strictness",
        choices=["exact", "strict", "lax"],
        default="exact",
        help="Blosum strictness setting. {DEFAULT: exact}",
    )
    par.add_argument(
        "-mm",
        "--mismatches",
        type=int,
        default=2,
        help="Mismatches allowed per trim. {DEFAULT: 2}",
    )
    par.add_argument(
        "-m",
        "--matches",
        type=int,
        default=6,
        help="Number of base pairs which must match references. {DEFAULT: 6}",
    )  #
    par.add_argument(
        "-cc",
        "--column-cull",
        type=float,
        default=0.0,
        help="Percentage of references that must contain data in this column. {DEFAULT: 0.0}",
    )
    par.add_argument(
        "-gt",
        "--gap-threshold",
        type=float,
        default=0.50,
        help="Percentage of references which must contain a gap to allow a gap match. {DEFAULT: 0.50}",
    )
    par.add_argument(
        "-bp",
        "--min-aa",
        "--base-pair",
        dest="base_pair",
        type=int,
        default=15,
        help="Minimum non-gap amino acids after cull to retain a sequence. "
        "{DEFAULT: 15}",
    )
    par.add_argument(
        "-kc",
        "--keep-codons",
        action="store_true",
        default=False,
        help="Disables stop codon inner cull.",
    )


def flexcull(args):
    """Run flexcull per input and show format help on failure.

    Args:
    ----
        args (Any): Parsed command-line arguments.
    Returns:
    -------
        None: None.
    """
    from . import flexcull

    attempted = failed = 0
    for this_flex_args, is_genome in iterate_args_per_input(args):
        attempted += 1
        if not flexcull.main(this_flex_args, is_genome):
            _show_format_help(args, add_blank_line=True)
            failed += 1
    return stage_outcome(attempted, failed)


def finalize(args):
    """Finalize output data.

    Args:
    ----
        args (Any): Parsed command-line arguments.
    Returns:
    -------
        None: None.
    """
    from . import finalize

    if not finalize.main(args):
        _show_format_help(args)
        return False


def subcmd_finalize(subparsers):
    """Register the finalize subcommand parser.

    Args:
    ----
        subparsers (Any): Subparser collection returned by `argparse.ArgumentParser.add_subparsers()`.
    Returns:
    -------
        None: None.
    """
    par = subparsers.add_parser(
        "finalize",
        help="Contains a handful of useful functions to finalize a dataset and prepare it for analysis. ",
    )

    par.add_argument(
        "INPUT",
        help="Path to input directory",
        action="extend",
        nargs="+",
    )
    par.add_argument(
        "-tc",
        "--taxacull",
        type=float,
        default=0,
        help="Culls loci with a taxa count below the specified percentage of the global VALID taxa count. {DEFAULT: 0.0}",
    )
    par.add_argument(
        "-lc",
        "--localcull",
        type=float,
        default=0,
        help="Min percent of non-gap characters a column must hold, measured against the taxa present in that gene. {DEFAULT: 0.0}",
    )
    par.add_argument(
        "-cc",
        "--completeness",
        type=float,
        default=0,
        help="Min percent of non-gap characters a column must hold, measured against the global taxa count. Also kicks genes below the bar, and is applied before concatenation. {DEFAULT: 0.0}",
    )
    par.add_argument(
        "-k",
        "--kick",
        type=str,
        default=None,
        help="Kicks taxa listed in a newline-delimited file.",
    )
    par.add_argument(
        "-ri",
        "--replace-internals",
        type=str,
        default=None,
        help="Replace internal gaps with supplied character. {DEFAULT: OFF}",
    )
    par.add_argument(
        "-cs",
        "--column-stats",
        action="store_true",
        help="Write per-gene column statistics (informative sites, USCOs, occupancy) to ColumnStats_<name>.csv.",
    )
    par.add_argument(
        "-tf",
        "--target-file",
        type=str,
        default="",
        help="Path to a newline-delimited file of genes to retain; all others are dropped.",
    )
    par.add_argument(
        "-n",
        "--names-csv",
        type=str,
        default="names.csv",
        help="Filename of the names CSV inside each taxa folder, read by "
        "--rename and --scrape. {DEFAULT: names.csv}",
    )

    par.add_argument(
        "-ka",
        "--kick-ambiguities",
        type=float,
        default=0.5,
        help="Maximum percentage of ambiguities allowed in a sequence. {DEFAULT: 0.5}",
    )
    par.add_argument(
        "--min-aa",
        "-mb",
        "--min-bp",
        dest="min_bp",
        type=int,
        default=30,
        help="Minimum non-gap amino acids a sequence must retain to be kept. "
        "{DEFAULT: 30}",
    )
    par.add_argument(
        "-kr",
        "--keep-references",
        action="store_true",
        help="Keep reference sequences in the output (by default they are excluded).",
    )
    par.add_argument(
        "-kt",
        "--keep-truncated",
        action="store_true",
        help="Keep isoforms tagged truncated or repeat_copy by pseudogene detection (by default they are dropped).",
    )
    par.add_argument(
        "--collapse-isoforms",
        action="store_true",
        help="Keep only the best isoform of each gene copy per taxa (by default every coding path is kept).",
    )
    par.add_argument(
        "-ct",
        "--count",
        action="store_true",
        help="Count taxa in each gene and output to csv file.",
    )
    par.add_argument(
        "-s",
        "--scrape",
        action="store_true",
        help="Scrape taxonomy using NCBI and organism names in the names.csv.",
    )
    par.add_argument(
        "-pos",
        "--position",
        type=str,
        default="123",
        help="Codon positions to keep. Any combination of 1,2,3. {DEFAULT: 123}",
    )
    par.add_argument(
        "-stop",
        "--stopcodon",
        action="store_true",
        help="Replace Stop Codons with X for AA and N for NT.",
    )
    par.add_argument(
        "-r",
        "--rename",
        action="store_true",
        help="Rename candidate scaffold using names.csv file.",
    )
    par.add_argument(
        "-con",
        "--concat",
        action="store_true",
        help="Merge resulting on target genes into a final fasta file.",
    )
    par.add_argument(
        "-rt",
        "--root",
        type=str,
        help="Root taxa used to start the concatenated alignment.",
    )
    par.add_argument(
        "-app",
        "--append",
        action="store_true",
        help="Append every surviving sequence from every gene into a single "
        "fasta per type, with gap characters stripped, one record per "
        "sequence.",
    )
    par.add_argument(
        "-cov",
        "--coverage",
        type=int,
        default=0,
        help="Minimum coverage percent needed for a sequence to pass the post kick-column filter. {DEFAULT: 0 (off)}",
    )
    par.add_argument(
        "-rcov",
        "--ref-coverage",
        type=int,
        default=0,
        help="Minimum percent of the reference gene length a cluster must "
        "recover, from cluster_coverage in the combined cluster CSV. "
        "{DEFAULT: 0 (off)}",
    )
    par.add_argument(
        "-nec",
        "--no-exon-curve",
        dest="exon_curve",
        action="store_false",
        default=True,
        help="Disable the exon-count easing, which by default relaxes "
        "--coverage and --ref-coverage for multi-exon clusters down to a 50%% "
        "floor at 15 exons. Clusters of 5 exons or fewer always pay the full "
        "bar either way.",
    )
    par.add_argument(
        "-sg",
        "--strip-gaps",
        action="store_true",
        help="Remove every gap character from each sequence, collapsing residues to the left.",
    )
    par.set_defaults(func=finalize, formathelp=par.format_help, needs_orthoset=False)


def subcmd_download(sp):
    """Register the download subcommand parser.

    Args:
    ----
        sp (Any): Subparser collection returned by `argparse.ArgumentParser.add_subparsers()`.
    Returns:
    -------
        None: None.
    """
    par = sp.add_parser(
        "download",
        help="Download fastq or genome assembly files from www.ncbi.nlm.nih.gov",
    )
    par.add_argument(
        "INPUT",
        help="Path to the .csv, .tsv or .xlsx accession list. Uses the "
             "'Assembly Accession' column when the header names one, else the "
             "first column. GCA_/GCF_ accessions download as genome FASTA.",
    )
    par.add_argument(
        "-b",
        "--bin",
        help="Path to SRA Toolkit. Will try system's PATH if not used.",
        required=False,
    )
    par.add_argument(
        "-wgs",
        "--wgs",
        help="Download from wgs.",
        action="store_true",
    )
    par.set_defaults(func=download, formathelp=par.format_help)


def download(argsobj):
    """Download the requested data.

    Args:
    ----
        argsobj (Any): Parsed command-line arguments.
    Returns:
    -------
        None: None.
    """
    from .tools import download

    if not download.main(argsobj):
        print()
        print(argsobj.formathelp())
        return False


def subcmd_archive(sp):
    """Register the archive subcommand parser.

    Args:
    ----
        sp (Any): Subparser collection returned by `argparse.ArgumentParser.add_subparsers()`.
    Returns:
    -------
        None: None.
    """
    par = sp.add_parser("archive", help="Recursive archiver/unarchiver")  # TODO add me
    par.add_argument(
        "INPUT",
        help="Path to input directory.",
        action="extend",
        nargs="+",
    )
    par.add_argument(
        "-sd",
        "--specific-directories",
        help="Directories to archive/unarchive.",
        action="extend",
        nargs="+",
    )
    par.add_argument(
        "-u",
        "--unarchive",
        default=False,
        action="store_true",
        help="Unarchive directories.",
    )
    par.add_argument(
        "-ko",
        "--keep-original",
        default=False,
        action="store_true",
        help="Keep the source after the operation: the folder after archiving, the .tar after unarchiving.",
    )
    par.set_defaults(func=archive, formathelp=par.format_help)


def archive(argsobj):
    """Archive the target files.

    Args:
    ----
        argsobj (Any): Parsed command-line arguments.
    Returns:
    -------
        None: None.
    """
    from .tools import archive

    if not archive.main(argsobj):
        print()
        print(argsobj.formathelp())
        return False


def subcmd_repack(sp):
    """Register the repack subcommand parser."""
    par = sp.add_parser(
        "repack",
        help="Convert genome sequence stores to 2-bit chunks (chunk-v2), in place.",
        description="Convert each genome's sequences/nt store from text chunks (chunk-v1) to "
        "2-bit chunks (chunk-v2). Each store is verified before and after; a store that fails "
        "or is open in another process is left as it was. Code older than sapphyre_tools "
        "0.13.20 cannot read converted stores.",
    )
    par.add_argument(
        "INPUT",
        help="Taxon folders, or folders of them (e.g. datasets/Arthropoda).",
        action="extend",
        nargs="+",
    )
    par.add_argument(
        "--dry-run",
        default=False,
        action="store_true",
        help="List what would be converted, with chunk counts and time estimates; write nothing.",
    )
    par.set_defaults(func=repack, formathelp=par.format_help)


def repack(argsobj):
    """Convert genome sequence stores to chunk-v2."""
    from .tools import repack

    return repack.main(argsobj)


def subcmd_makeref(sp):
    """Register the makeref subcommand parser.

    Args:
    ----
        sp (Any): Subparser collection returned by `argparse.ArgumentParser.add_subparsers()`.
    Returns:
    -------
        None: None.
    """
    par = sp.add_parser("makeref", help="Reference set generation tool.")  # TODO add me
    par.add_argument(
        "INPUT",
        type=str,
        help="Input file for current set (Either folder containing .fa, .fa or .sqlite).",
    )
    par.add_argument(
        "-ra",
        "--realign",
        default=False,
        action="store_true",
        help="Realign sequences after outlier removal.",
    )
    par.add_argument(
        "-ss",
        "--skip-splice",
        default=False,
        action="store_true",
        help="Skip splice. Useful for non-orthodb inputs.",
    )
    par.add_argument(
        "-smh",
        "--skip-multi-headers",
        default=False,
        action="store_true",
        help="Skip checking for duplicate headers and appending _# to them.",
    )
    par.add_argument(
        "-sf",
        "--skip-deviation-filter",
        default=False,
        action="store_true",
        help="Skip the reference distance filter (the local check). The local check flags sequences "
        "with a stretch that matches their closest relatives from other species much worse than those "
        "relatives match each other, e.g. a wrong exon, start or end. Low-complexity residues (SEG) "
        "are not scored.",
    )
    par.add_argument(
        "-sv",
        "--skip-violation-filter",
        default=False,
        action="store_true",
        help="Skip reference violation filter.",
    )
    par.add_argument(
        "-lcd",
        "--local-check-drop",
        type=float,
        default=0.4,
        help="Local check: flag a 30-residue stretch whose BLOSUM62 similarity to its relatives falls "
        "this far below their agreement with each other, beyond the sequence's usual shortfall. {DEFAULT: 0.4}",
    )
    par.add_argument(
        "-lcw",
        "--local-check-whole-gap",
        type=float,
        default=0.5,
        help="Local check: flag a whole sequence whose usual shortfall against its relatives' agreement "
        "is at least this. {DEFAULT: 0.5}",
    )
    par.add_argument(
        "-aln",
        "--align",
        action="store_true",
        help="Align sequences using align method.",
        default=False,
    )
    par.add_argument(
        "-ct",
        "--count",
        action="store_true",
        help="Count taxon in each gene and output to csv file.",
        default=False,
    )
    par.add_argument(
        "-cp",
        "--cull-percent",
        help="Percentage of non-gap characters required for edge trim (percent of non gap characters >= this arg). {DEFAULT: 0}",
        type=float,
        default=0,
    )
    par.add_argument(
        "-ci",
        "--cull-internal",
        help="Max percentage of gap characters allowed internally (pass if percent of gap characters <= this arg). "
        "Applied to cleaned output after the violation filter and local check, so gaps are counted over the kept sequences. {DEFAULT: 100}",
        type=float,
        default=100,
    )
    par.add_argument(
        "-ncg",
        "--non-coding-genes",
        type=str,
        help="A newline-delimited file containing genes that are allowed to contain stop codons.",  # TODO elaborate why
        default=None,
    )
    par.add_argument(
        "-k",
        "--kick",
        type=str,
        help="A newline delimited file containing taxon to kick.",
        default=None,
    )
    par.add_argument(
        "-dmd",
        "--diamond",
        action="store_true",
        help="Generate diamond database.",
        default=False,
    )
    par.add_argument(
        "-all",
        "--all",
        action="store_true",
        help="Run every optional step: equivalent to --align --count --diamond.",
        default=False,
    )
    par.add_argument(
        "-ro",
        "--ref-order-only",
        action="store_true",
        help="Only store the reference order of genes over 200 references in an existing set "
        "(written by --diamond); -gfm multi groups their references from it.",
        default=False,
    )
    par.add_argument(
        "-m",
        "--align-method",
        choices=["clustal", "mafft", "famsa"],
        default="famsa",
        help="What alignment method to use. {DEFAULT: famsa}",
    )
    par.add_argument(
        "-at",
        "--align-threads",
        type=int,
        default=1,
        help="Number of threads to use for alignment. {DEFAULT: 1}",
    )
    par.add_argument(
        "-s",
        "--set",
        type=str,
        help="Name of the current set being produced/modified.",
    )
    par.add_argument(
        "-od",
        "--orthoset-dir",
        type=str,
        default="orthosets",
        help="Path to the Orthosets dir. {DEFAULT: orthosets}",
    )
    par.add_argument(
        "-ovw",
        "--overwrite",
        action="store_true",
        help="Overwrite existing files.",
    )
    par.set_defaults(func=makeref, formathelp=par.format_help)


def makeref(argsobj):
    """Run makeref and show format help on failure.

    Args:
    ----
        argsobj (Any): Parsed command-line arguments.
    Returns:
    -------
        None: None.
    """
    from . import makeref

    if not makeref.main(argsobj):
        print()
        print(argsobj.formathelp())
        return False


def subcmd_wrap_final(sp):
    """Register the wrap final subcommand parser.

    Args:
    ----
        sp (Any): Subparser collection returned by `argparse.ArgumentParser.add_subparsers()`.
    Returns:
    -------
        None: None.
    """
    par = sp.add_parser(
        "reconcile",
        help="Wrapper for multi-taxa MSA generation. Merges AA and NT data files across multiple taxa into a "
        "single AA and NT pair per gene, generates an alignment, and produces final scaffolds.",
    )
    par.add_argument("INPUT", help="Paths of directories.", action="extend", nargs="+")
    combine_args(par)
    align_args(par, realign_default=True)
    merge_args(par, True, True, True)
    par.set_defaults(func=wrap_final, formathelp=par.format_help, needs_orthoset=True)


def wrap_final(argsobj):
    """Wrap final.

    Args:
    ----
        argsobj (Any): Parsed command-line arguments.
    Returns:
    -------
        None: None.
    """
    from . import combine, merge
    from . import aligner

    # A decontam of an earlier run left these; merge reads them in place of
    # the alignment made below.
    for stale in ("aa_blasted", "nt_blasted"):
        rmtree(os.path.join(argsobj.output_directory, stale), ignore_errors=True)

    ok = True
    print("Triggering Combine")
    if not combine.main(argsobj):
        print()
        print(argsobj.formathelp())
        return False

    current_args = vars(argsobj)
    current_args["INPUT"] = [argsobj.output_directory]
    next_args = argparse.Namespace(**current_args)

    for this_args, _ in iterate_args_per_input(next_args):
        print("Triggering Align.")
        if not aligner.main(this_args, False, True):
            print()
            print(argsobj.formathelp())
            ok = False

    if argsobj.gene_finding_mode == "normal":
        print("Triggering Merge.")
        if not merge.main(next_args):
            print()
            print(argsobj.formathelp())
            ok = False
    return ok


def iterate_args(parser):
    """Register CLI arguments for iterate.

    Args:
    ----
        parser (Any): Argument parser instance to configure.
    Returns:
    -------
        None: None.
    """
    parser.add_argument(
        "-fhm",
        "--filter-hmm-misses",
        action="store_true",
        default=False,
        help="Drop candidates with no passing HMM hit instead of carrying them "
        "into the next iteration.",
    )
    parser.add_argument(
        "-re",
        "--read-existing",
        action="store_true",
        default=False,
        help="Reuse the existing iteration output instead of regenerating it.",
    )
    parser.add_argument(
        "-mds",
        "--min-domain-score",
        type=float,
        default=0.0,
        help="Min HMM domain score for a candidate to seed the next iteration. "
        "{DEFAULT: 0.0 (no filter)}",
    )
    parser.add_argument(
        "-mnfs",
        "--min-full-score",
        type=float,
        default=0.0,
        help="Min HMM full-sequence score for a candidate to seed the next "
        "iteration. {DEFAULT: 0.0 (no filter)}",
    )
    parser.add_argument(
        "-mev",
        "--max-evalue",
        type=float,
        default=float("inf"),
        help="Max HMM evalue for a candidate to seed the next iteration. "
        "{DEFAULT: no limit}",
    )
    parser.add_argument(
        "--max-refs-per-gene",
        type=int,
        default=200,
        help="Maximum number of references to place in each generated gene file.",
    )
    parser.add_argument(
        "-cpsr",
        "--candidates-per-seed-ref",
        type=int,
        default=2,
        help="Required HMM-passing candidates per seeded top-reference. Top-refs are capped at floor(candidates / value) per gene; e.g. with default 2, 100 candidates seed at most 50 top-refs. Set to 0 to disable.",
    )


def subcmd_iterate(subparsers):
    """Register the iterate subcommand parser.

    Args:
    ----
        subparsers (Any): Subparser collection returned by `argparse.ArgumentParser.add_subparsers()`.
    Returns:
    -------
        None: None.
    """
    parser = subparsers.add_parser(
        "iterate",
        help="A tool to convert a dataset into a refset for reprocessing.",
    )
    parser.add_argument(
        "INPUT",
        help="Path to input directory",
        action="extend",
        nargs="+",
    )
    iterate_args(parser)
    parser.set_defaults(func=run_iterate, formathelp=parser.format_help, needs_orthoset=True)


def run_iterate(args):
    """Run iterate.

    Args:
    ----
        args (Any): Parsed command-line arguments.
    Returns:
    -------
        None: None.
    """
    from . import iterate

    result = iterate.main(args)
    if not result:
        print()
        print(args.formathelp())
    return result


def subcmd_auto(subparsers):
    """Register the auto subcommand parser.

    Args:
    ----
        subparsers (Any): Subparser collection returned by `argparse.ArgumentParser.add_subparsers()`.
    Returns:
    -------
        None: None.
    """
    par = subparsers.add_parser(
        "auto",
        help="A wrapper which enables automatic dataset processing. Also allows the use of a predefined config file, and the ability to start at any point within the pipeline.",
    )
    par.add_argument(
        "INPUT",
        help="Path to input directory",
        action="extend",
        nargs="+",
    )
    par.add_argument(
        "-iter",
        "--iterate",
        type=int,
        default=0,
        help="Iterate on datasets x times for multi GFM. {DEFAULT: 0 (no iteration)}",
    )
    par.add_argument(
        "-w",
        "--whitelist",
        type=str,
        default=None,
        help="Path to a txt file containing target genes for output. Outputs all genes if not specified.",
    )
    par.add_argument(
        "-b",
        "--blacklist",
        type=str,
        default=None,
        help="Path to a txt file containing genes to blacklist.",
    )
    par.add_argument(
        "-in",
        "--in-folder",
        type=str,
        default="datasets",
        help="Input folder. {DEFAULT: datasets}",
    )
    par.add_argument(
        "-rcp",
        "--required-coverage-percent",
        type=float,
        default=0.5,
        help="Minimum coverage required to pass sequences in coverage output. {DEFAULT: 0.5}",
    )
    par.add_argument(
        "--famsa-threads",
        dest="famsa_threads",
        type=int,
        default=1,
        help="Number of threads for FAMSA reference alignment. {DEFAULT: 1}",
    )
    par.add_argument(
        "-ml",
        "--merge-log",
        type=str,
        default=None,
        help="Overwrites the merge cluster log file with the specified path for all taxa.",
    )
    par.add_argument(
        "--no-column-cull",
        dest="disable_column_cull",
        action="store_true",
        help="Disable silent column culling in aligner output.",
    )
    par.add_argument(
        "-it",
        "--input-type",
        default="detect",
        choices=["detect", "reads", "genomic"],
        type=str,
        help="Input dataset type",
    )
    par.add_argument(
        "-ovw", "--overwrite", action="store_true", help="Enables overwrite for the first script. All subsequent scripts will always overwrite"
    )
    par.add_argument(
        "-novw", "--never_overwrite", action="store_true", help="Never overwrite existing outputs in any stage; reuse or skip existing files. Overrides the default where downstream stages always overwrite."
    )
    par.add_argument(
        "-s",
        "--start",
        type=str,
        default="prepare",
        help="Module to start from. {DEFAULT: prepare}",
    )
    par.add_argument(
        "--solo",
        action="store_true",
        default=False,
        help="Skip trying to glob *.fa from the input directory.",
    )
    par.add_argument(
        "-cfg",
        "--config",
        type=str,
        default=None,
        help="Config file to use. If not specified, will use default configuration.",
    )
    par.add_argument(
        "-fb",
        "--force-blosum",
        action="store_true",
        help="Force blosum outlier removal to run regardless of gene finding mode.",
    )
    par.add_argument(
        "-msl",
        "--min-seq-length",
        type=int,
        default=None,
        help="Prepare's minimum read length, overriding the config. {DEFAULT: the config's value, 90}",
    )
    par.add_argument(
        "-mo",
        "--min-orf",
        type=int,
        default=None,
        help="Diamond's shortest open reading frame in amino acids, overriding the config. "
        "Reads shorter than three times this are never searched. {DEFAULT: the config's value, 30}",
    )
    par.add_argument(
        "--log-errors",
        action="store_true",
        help="In the end-of-run failure summary, print the full traceback for each failed input instead of a one-line reason.",
    )
    par.set_defaults(func=auto, formathelp=par.format_help, needs_orthoset=True)


def auto(args):
    """Run the auto pipeline and show format help on failure.

    Args:
    ----
        args (Any): Parsed command-line arguments.
    Returns:
    -------
        None: None.
    """
    from . import auto

    result = auto.main(args)
    if not result:
        print()
        print(args.formathelp())
    return result


def subcmd_crosscontam(subparser):
    """Register the cross contam subcommand parser.

    Args:
    ----
        subparser (Any): Subparser collection returned by `argparse.ArgumentParser.add_subparsers()`.
    Returns:
    -------
        None: None.
    """
    parser = subparser.add_parser(
        "crosscontam",
        help="Remove cross-contaminated sequences shared near-identically across taxa, then rerun merge.",
    )

    parser.add_argument(
        "INPUT",
        help="Path to input directory",
        action="extend",
        nargs="+",
    )
    merge_args(parser, True, True, False)
    parser.add_argument(
        "-n",
        "--names",
        default=None,
        help="Path to an Excel/CSV of id,name,group,batch. Libraries sharing a "
        "group are never kicked against each other. A two-column file is read "
        "as id,group; a template is written if the file does not exist.",
        type=str,
    )
    parser.add_argument(
        "-w",
        "--whitelist",
        type=str,
        default=None,
        help="Path to a list of external/reference taxa IDs, one per line. "
        "Left out of the check entirely: never removed, never the reason "
        "another sequence is removed, and absent from the reports.",
    )
    parser.add_argument(
        "-ovw",
        "--overwrite",
        action="store_true",
        help="Force-regenerate the per-gene BLAST databases and results instead of reusing the cached ones.",
    )
    parser.add_argument(
        "-smr", "--skip-merge-rerun", action="store_true", help="Skip rerunning merge"
    )
    parser.add_argument(
        "--global-check",
        action="store_true",
        help="Run one BLAST check per gene across all input folders.",
    )
    parser.add_argument(
        "--foreign-blocks",
        action="store_true",
        help="With --global-check, also cut sequence blocks whose k-mers belong to another group. "
        "Off by default: between related groups it cuts native sequence, genomes included.",
    )
    parser.add_argument(
        "--similarity-log-format",
        choices=["txt", "csv"],
        default="txt",
        help="Output format for 99perc_similarity logs.",
    )
    parser.set_defaults(func=crosscontam, formathelp=parser.format_help)


def crosscontam(args):
    """Run cross-contamination checks and optionally rerun Merge.

    Args:
    ----
        args (Any): Parsed command-line arguments.
    Returns:
    -------
        None: None.
    """
    from .tools import crosscontam

    # Decide which mode to run
    if args.global_check:
        ok = crosscontam.global_main(args)
    else:
        ok = crosscontam.main(args)  # current per-folder behavior

    if not ok:
        print()
        print(args.formathelp())
        return False

    if args.skip_merge_rerun:
        return

    print("Triggering Merge.")
    from . import merge

    if not merge.main(args):
        print()
        print(args.formathelp())
        return False


def subcmd_decontam(subparser):
    """Register the decontam subcommand parser.

    Args:
    ----
        subparser (Any): Subparser collection returned by `argparse.ArgumentParser.add_subparsers()`.
    Returns:
    -------
        None: None.
    """
    parser = subparser.add_parser(
        "decontam",
        help="Remove sequences that cannot be tied to the target clade, then rerun merge.",
    )

    parser.add_argument(
        "INPUT",
        help="Path to input directory",
        action="extend",
        nargs="+",
    )
    merge_args(parser, True, True, False)
    parser.add_argument(
        "-w",
        "--whitelist",
        type=str,
        default=None,
        help="Path to a list of trusted taxa IDs, one per line: genomes or libraries "
        "known to belong to the target clade and present in this folder. A contig is "
        "anchored when it matches one of them, directly or through another contig "
        "that does, so a taxon outside the clade must not be listed. Trusted taxa "
        "are never filtered. Required unless --scan.",
    )
    parser.add_argument(
        "-ex",
        "--exempt",
        type=str,
        default=None,
        help="Path to a list of taxa IDs to pass through untouched, one per line, "
        "such as outgroups. They are never filtered and anchor nothing.",
    )
    parser.add_argument(
        "-icr",
        "--in-clade-refs",
        type=str,
        default=None,
        help="Path to a list of ortholog reference names (header field 2) that "
        "belong to the target clade, one per line. Inferred from the anchored "
        "contigs when omitted.",
    )
    parser.add_argument(
        "-n",
        "--names",
        default=None,
        help="Path to an Excel/CSV of id,name,group,batch. Names label the "
        "reports; pairs sharing a group are left out of the batch comparison; "
        "batch says which libraries were sequenced together and is read from "
        "the library id when it carries a flowcell. Optional.",
        type=str,
    )
    parser.add_argument(
        "-db",
        "--drop-below",
        type=float,
        default=30,
        help="Anchored percent below which a library is marked drop. {DEFAULT: 30}",
    )
    parser.add_argument(
        "-ma",
        "--mixed-above",
        type=float,
        default=15,
        help="Foreign percent at or above which a library is marked mixed and "
        "loses every unanchored contig. {DEFAULT: 15}",
    )
    parser.add_argument(
        "-dl",
        "--drop-libraries",
        action="store_true",
        help="Remove libraries marked drop from the output entirely instead of "
        "only listing them in decontam_kick.txt.",
    )
    parser.add_argument(
        "-ovw",
        "--overwrite",
        action="store_true",
        help="Force-regenerate the per-gene BLAST databases and results instead of reusing the cached ones.",
    )
    parser.add_argument(
        "-smr", "--skip-merge-rerun", action="store_true", help="Skip rerunning merge"
    )
    parser.add_argument(
        "-fm",
        "--foreign-match",
        action="store_true",
        help="Remove a contig only when it matches an --exempt taxon better than "
        "any taxon of the clade; contigs with no such match are kept. Replaces the "
        "anchoring test and needs --exempt.",
    )
    parser.add_argument(
        "--scan",
        action="store_true",
        help="Do not filter. Read Processed/Target/aa and report taxa whose "
        "differences from conserved columns arrive in dense runs.",
    )
    parser.set_defaults(func=decontam, formathelp=parser.format_help)


def decontam(args):
    """Run clade-membership decontamination and optionally rerun Merge.

    Args:
    ----
        args (Any): Parsed command-line arguments.
    Returns:
    -------
        None: None.
    """
    from .tools import decontam

    if args.scan:
        if not decontam.scan_main(args):
            print()
            print(args.formathelp())
            return False
        return

    if not decontam.main(args):
        print()
        print(args.formathelp())
        return False

    if args.skip_merge_rerun:
        return

    print("Triggering Merge.")
    from . import merge

    if not merge.main(args):
        print()
        print(args.formathelp())
        return False


def subcmd_flanks(subparser):
    """Register the flanks subcommand parser."""
    parser = subparser.add_parser(
        "flanks",
        help="Optional: recover flanks and introns from the reads behind each merged row "
        "and write them beside the coding columns.",
    )
    parser.add_argument(
        "INPUT",
        help="Reconcile output folders, after crosscontam",
        action="extend",
        nargs="+",
    )
    parser.add_argument(
        "--reads",
        required=True,
        help="Folder holding each sample's prepared <sample>.fa folder, directly or under a "
        "subfolder named like the input folder.",
    )
    parser.add_argument(
        "--out",
        required=True,
        help="Output root. Each input folder is written to <out>/<folder>/merge/nt.",
    )
    parser.add_argument(
        "--rounds",
        type=int,
        default=4,
        help="Extension rounds over all reads of a sample after the first pass. {DEFAULT: 4}",
    )
    parser.add_argument(
        "--no-introns",
        action="store_true",
        help="Recover flanks past the row ends only.",
    )
    parser.add_argument(
        "--no-trim",
        action="store_true",
        help="Keep every flank and intron column: no identity or occupancy trim.",
    )
    parser.add_argument(
        "--occupancy",
        type=float,
        default=0.65,
        help="Share of a gene's samples a column needs: intron columns held by fewer are dropped, and "
        "flanks are cut back to their last such column. 0 keeps every column. {DEFAULT: 0.65}",
    )
    parser.add_argument(
        "--agree",
        type=float,
        default=0.7,
        help="Share of reads that must agree for growth to continue at a column. Below it a row-end "
        "flank stops and an intron follows the majority base; at 0.5 flanks follow it too. {DEFAULT: 0.7}",
    )
    parser.add_argument(
        "--side-align",
        choices=["place", "add", "group"],
        default="place",
        help="How unjoined intron sides join their block: place puts each side alone on the block's consensus, "
        "add aligns all sides together with the block (MAFFT --add, L-INS-i), group aligns each kind of side "
        "among itself and places the group. {DEFAULT: place}",
    )
    parser.add_argument(
        "--depth-jump",
        type=float,
        default=3.0,
        help="Stop growing an edge when its reads in a later round exceed both this many times its first round's "
        "and that count plus --depth-jump-floor: growth into a repeat. 0 turns it off. {DEFAULT: 3}",
    )
    parser.add_argument(
        "--depth-jump-floor",
        type=int,
        default=20,
        help="Reads above an edge's first-round count needed before --depth-jump can stop it, so edges at low "
        "depth are not stopped by a few extra reads. {DEFAULT: 20}",
    )
    parser.add_argument(
        "--side-trim",
        type=int,
        default=10,
        help="Bases dropped from the open end of each one-sided intron piece, where its reads thin out. 0 keeps "
        "them. {DEFAULT: 10}",
    )
    parser.add_argument(
        "--block-fit",
        choices=["slide", "none"],
        default="slide",
        help="A sample's intron whose own exon junction is not at its block's column: slide moves it over junction "
        "bases its attached end shares with the exon, so its sequence is kept; none writes it as is. {DEFAULT: slide}",
    )
    parser.add_argument(
        "--block-column",
        choices=["ranges", "fewest", "median"],
        default="ranges",
        help="Column an intron block goes after: ranges, the one the most pieces can slide to; fewest, the one "
        "leaving the fewest bases between junction and block; median of the samples' junctions. {DEFAULT: ranges}",
    )
    parser.set_defaults(func=flanks, formathelp=parser.format_help)


def flanks(args):
    """Run flank and intron recovery."""
    from .tools import flanks as flank_tool

    if not flank_tool.main(args):
        print()
        print(args.formathelp())
        return False
    return True


def subcmd_refine(subparser):
    """Register the refine subcommand parser."""
    parser = subparser.add_parser(
        "refine",
        help="Realign each contig to the other samples' contigs at the same gene, keep moves that "
        "match them clearly better, then rerun merge.",
    )
    parser.add_argument(
        "INPUT",
        help="Reconcile output folders",
        action="extend",
        nargs="+",
    )
    merge_args(parser, True, True, False)
    parser.add_argument(
        "-smr", "--skip-merge-rerun", action="store_true", help="Skip rerunning merge"
    )
    parser.set_defaults(func=refine, formathelp=parser.format_help)


def refine(args):
    """Run alignment refinement and optionally rerun Merge."""
    from .tools import refine as refine_tool

    if not refine_tool.main(args):
        print()
        print(args.formathelp())
        return

    if args.skip_merge_rerun:
        return

    print("Triggering Merge.")
    from . import merge

    if not merge.main(args):
        print()
        print(args.formathelp())


def subcmd_taxonomy_filler(subparser):
    """Register the taxonomy filler subcommand parser.

    Args:
    ----
        subparser (Any): Subparser collection returned by `argparse.ArgumentParser.add_subparsers()`.
    Returns:
    -------
        None: None.
    """
    parser = subparser.add_parser(
        "taxonomy", help="Fill in missing taxonomy information from NCBI."
    )
    parser.add_argument("INPUT", help="Input csv or excel file", type=str)
    parser.add_argument(
        "-of",
        "--output-fails",
        type=str,
        default=None,
        help="A path to a file to write failed organisms to.",
    )
    parser.add_argument(
        "-out",
        "--output",
        type=str,
        default=None,
        help="Overwrite the results file output path",
    )
    parser.add_argument(
        "-col",
        "--organism-col",
        type=str,
        default="search",
        help="The column in which the organism names are located. Search means try known possibilities.",
    )
    parser.set_defaults(func=taxonomy_filler, formathelp=parser.format_help)


def taxonomy_filler(args):
    """Run taxonomy filler and show format help on failure.

    Args:
    ----
        args (Any): Parsed command-line arguments.
    Returns:
    -------
        None: None.
    """
    from .tools import taxonomy_filler

    if not taxonomy_filler.main(args):
        print()
        print(args.formathelp())
        return False


def subcmd_isoform(subparser):
    """Register the isoform subcommand parser.

    Args:
    ----
        subparser (Any): Subparser collection returned by `argparse.ArgumentParser.add_subparsers()`.
    Returns:
    -------
        None: None.
    """
    parser = subparser.add_parser("isoform", help="Isoform filter.")
    parser.add_argument("INPUT", help="Input directory", type=str)
    parser.add_argument("OUTPUT", help="Output directory", type=str)
    parser.add_argument(
        "-alm",
        "--align-method",
        choices=["clustal", "mafft", "famsa"],
        default="famsa",
        help="Alignment method.",
    )
    parser.add_argument(
        "-tsv",
        "--tsv",
        type=str,
        help="TSV Path.",
    )
    parser.set_defaults(func=isoform, formathelp=parser.format_help)


def isoform(args):
    """Run isoform processing and show format help on failure.

    Args:
    ----
        args (Any): Parsed command-line arguments.
    Returns:
    -------
        None: None.
    """
    from .tools import isoform

    if not isoform.main(args):
        print()
        print(args.formathelp())


def subcmd_kraken_screen(subparser):
    """Register toolset kraken-screen: the prepare Kraken2 screen on already-prepared datasets."""
    parser = subparser.add_parser(
        "kraken-screen",
        help="Classify prepared read taxa with Kraken2 in one pass and save each taxon's kicks (kraken_kicks.tsv.gz); "
        "reads are not changed. Run again with --apply to remove the saved kicks. Genomes are skipped.",
    )
    parser.add_argument("INPUT", nargs="+", help="Dataset folders holding prepared taxa (or taxa folders).")
    parser.add_argument("-kdb", "--kraken-db", type=str, help="Kraken2 database directory. Required unless --apply.")
    parser.add_argument("--apply", action="store_true",
                        help="Remove the saved kicks from the sequences dbs. Kraken2 is not run.")
    parser.add_argument("--kraken-confidence", type=float, default=0.1, help="Kraken2 confidence threshold. {DEFAULT: 0.1}")
    parser.add_argument(
        "--kraken-taxa",
        type=lambda s: [int(taxid) for taxid in s.split(",")],
        default=[2, 2157, 10239, 4751, 9606],
        help="Comma-separated NCBI taxids whose reads are dropped, descendants included. {DEFAULT: 2,2157,10239,4751,9606 = Bacteria, Archaea, Viruses, Fungi, human}",
    )
    parser.add_argument("--kraken-bin", type=str, default="kraken2", help="Kraken2 executable. {DEFAULT: kraken2 on PATH}")
    parser.add_argument("--kraken-vertebrate", action="store_true", help="Ingroup is vertebrate: human (9606) reads are kept. The standard Kraken2 databases hold no vertebrate genome but human, so vertebrate ingroup reads land on human. {DEFAULT: off}")
    parser.add_argument("--kraken-chunk-size", type=float, default=None, help="Load the Kraken2 table this many GB at a time; calls are unchanged and all reads are held in memory. Needs a Kraken2 build with --chunk-size (see --kraken-bin). {DEFAULT: off, full table}")
    parser.set_defaults(func=kraken_screen, formathelp=parser.format_help)


def kraken_screen(args):
    """Run the Kraken2 screen on prepared taxa."""
    from pathlib import Path
    from .utils.common import sequences_db_path
    from .utils.kraken_screen import apply_kicks, classify_taxa, dropped_taxa

    if not args.apply and not args.kraken_db:
        logv("ERROR: --kraken-db is required unless --apply is set.", level=0)
        return False
    ok = True
    for folder in args.INPUT:
        folder = Path(folder)
        taxa = [folder] if Path(sequences_db_path(str(folder))).exists() else sorted(
            d for d in folder.iterdir() if d.is_dir() and Path(sequences_db_path(str(d))).exists()
        )
        ok &= apply_kicks(taxa, args.kraken_vertebrate) if args.apply else classify_taxa(
            taxa, args.kraken_db, dropped_taxa(args.kraken_taxa, args.kraken_vertebrate), args.kraken_confidence,
            args.processes, args.kraken_bin, args.kraken_chunk_size)
    return ok


def subcmd_toolset(subparser):
    """Register the toolset subcommand parser.

    Args:
    ----
        subparser (Any): Subparser collection returned by `argparse.ArgumentParser.add_subparsers()`.
    Returns:
    -------
        None: None.
    """
    parser = subparser.add_parser(
        "toolset",
        help="A set of useful tools developed with integration to the pipeline.",
    )
    sub_sub_parser = parser.add_subparsers()

    subcmd_taxonomy_filler(sub_sub_parser)
    subcmd_download(sub_sub_parser)
    subcmd_isoform(sub_sub_parser)
    subcmd_archive(sub_sub_parser)
    subcmd_repack(sub_sub_parser)
    subcmd_crosscontam(sub_sub_parser)
    subcmd_decontam(sub_sub_parser)
    subcmd_flanks(sub_sub_parser)
    subcmd_refine(sub_sub_parser)
    subcmd_kraken_screen(sub_sub_parser)


# Binaries each command shells out to, keyed by its handler's name.
# bathbuild/bathsearch/bathalign are BATH: the hmmsearch stage searches with
# BATH, align (and reconcile) aligns with it and exonfill (in outlier) builds its
# models with it. HMMER's hmmsearch/hmmbuild remain for iterate. Commands not
# listed (finalize, prepare, combine, merge, reporter, flexcull, the toolset)
# call none of them, so they run on a machine with none of the search tools.
_REQUIRED_BINARIES = {
    "diamond": ("diamond",),
    "hmmsearch": ("bathbuild", "bathsearch"),
    "outlier": ("bathbuild",),
    "align": ("bathbuild", "bathalign"),
    "wrap_final": ("bathbuild", "bathalign"),
    "run_iterate": ("diamond", "hmmsearch", "hmmbuild"),
    "auto": ("diamond", "hmmsearch", "hmmbuild", "bathbuild", "bathsearch", "bathalign"),
    "flanks": ("grep",),
}


def _check_required_binaries(args):
    """Raise when a binary the selected command needs is missing from PATH.

    Reports every missing binary at once rather than failing on the first, so
    one run tells the user everything they have to install.
    """
    command = args.func.__name__
    required = _REQUIRED_BINARIES.get(command, ())
    # makeref shells out to diamond only for --diamond (makedb) and to order
    # the references of very large genes (--diamond and --ref-order-only).
    if command == "makeref" and (args.diamond or args.all or args.ref_order_only):
        required = ("diamond",)
    missing = [binary for binary in required if not which(binary)]
    if missing:
        raise FileNotFoundError(
            f"Binary not found in PATH: {', '.join(missing)}. "
            "Verify installation or permissions."
        )


def _reexec_with_jemalloc():
    """Restart under jemalloc when available; glibc strands long-run memory."""
    if not sys.platform.startswith("linux") or "jemalloc" in os.environ.get("LD_PRELOAD", ""):
        return
    from ctypes.util import find_library

    lib = find_library("jemalloc")
    if lib:
        env = {**os.environ, "LD_PRELOAD": " ".join(filter(None, (lib, os.environ.get("LD_PRELOAD"))))}
        os.execve(sys.executable, sys.orig_argv, env)


def main():
    """Run the top-level CLI entry point.

    Args:
    ----
        None
    Returns:
    -------
        None: None.
    """
    _reexec_with_jemalloc()
    parser = CaseInsensitiveArgumentParser(
        prog="sapphyre",
        # TODO write me
        description=f"sapphyre {__version__}\n\n"
        "Order: Prepare, Diamond, Hmmsearch, Reporter, "
        "Align, FlexCull (optional), Outlier, Merge, Reconcile, Finalize",
        epilog="sapphyre  Copyright (C) 2024  Sapphyre Team\n"
        "License GPLv3+: GNU GPL version 3 or later <https://gnu.org/licenses/gpl.html>.\n"
        "This program comes with ABSOLUTELY NO WARRANTY.\n"
        "This is free software, and you are welcome to redistribute it "
        "under certain conditions.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "-V",
        "--version",
        action="version",
        version=f"sapphyre {__version__}",
        help="Show the sapphyre version and exit.",
    )
    parser.add_argument(
        "-c",
        "--compress",
        action="store_false",
        default=True,
        help="Write plain fasta instead of gzip. Output is gzip-compressed by default.",
    )
    parser.add_argument(
        "--archive-checkpoints",
        dest="archive_checkpoints",
        action="store_true",
        default=False,
        help="Enable store-only tarring of completed intermediate output folders "
        "(aa/nt checkpoints) once a downstream stage consumes them. The hmmsearch, top and "
        "bhmm folders are always tarred. {DEFAULT: archiving off}",
    )
    parser.add_argument(
        "--bhmm-cache",
        dest="bhmm_cache",
        type=str,
        default=None,
        help="Folder of BATH profiles shared between runs. A profile built from the same references "
        "is stored once there, and each run's bhmm folder holds hard links to it (copies across "
        "filesystems). A profile no run links to any more has a link count of 1. {DEFAULT: off}",
    )
    parser.add_argument(
        "-gfm",
        "--gene-finding-mode",
        type=str,
        default="normal",
        choices=[
            "normal",
            "multi",
            "exonfinder",
        ],
        help="Pipeline behaviour preset; branches stage logic throughout the run. {DEFAULT: normal}",
    )
    parser.add_argument(
        "-t",
        "--table",
        type=int,
        default=1,
        help="NCBI Table ID for translation. {DEFAULT: 1}",
    )
    parser.add_argument(
        "-v",
        "--verbose",
        action="count",
        default=0,
        help="Verbosity level. Repeat for increased verbosity.",
    )
    parser.add_argument(
        "-d",
        "--debug",
        action="count",
        default=0,
        help="Debug level. Repeat for increased debug.",
    )
    parser.add_argument(
        "--log-file",
        type=str,
        default=None,
        help="Write all logv output to this file instead of each taxa's logs/run.log.",
    )
    parser.add_argument(
        "-p",
        "--processes",
        type=int,
        default=1,
        help="Number of threads used to call processes. {DEFAULT: 1}",
    )
    parser.add_argument(
        "--nt-compression",
        type=str,
        choices=("zstd", "lz4", "snappy", "none"),
        default=NT_COMPRESSION_DEFAULT,
        help="RocksDB codec for the sequences (nt) DB. This DB holds the genome "
        "and dominates storage, so it defaults to the best-compressing codec. "
        "lz4 is ~1.9x faster to read/write but ~74%% larger on disk. "
        "{DEFAULT: %(default)s}",
    )
    parser.add_argument(
        "--hits-compression",
        type=str,
        choices=("zstd", "lz4", "snappy", "none"),
        default=HITS_COMPRESSION_DEFAULT,
        help="RocksDB codec for the hits DB. This DB is small relative to the "
        "genome, so it defaults to the faster codec (~1.9x faster read/write) "
        "and pays little extra disk for it. {DEFAULT: %(default)s}",
    )
    parser.add_argument(
        "-oi",
        "--orthoset-input",
        type=str,
        default="orthosets",
        help="Path to directory of Orthosets folder. {DEFAULT: orthosets}",
    )
    parser.add_argument(
        "-os",
        "--orthoset",
        type=str,
        default=None,
        help="Current Orthoset to be used. Required by subcommands that operate on an orthoset.",
    )
    parser.add_argument(
        "-mfs",
        "--map-full-seq",
        action="store_true",
        help="Emit the full parent sequence for each hmmsearch hit instead of only the mapped region.",
    )
    parser.add_argument(
        "--keep-all-mappings",
        action="store_true",
        help="Reads only: keep every mapping of a read. Skips the hmmsearch multi-gene filter and the reporter's duplicate removal. Later stages still apply.",
    )
    parser.add_argument(
        "-cd",
        "--cluster-max-distance",
        type=int,
        default=200,
        help="Max node-ID distance for merging clusters in directional clustering. The hmmsearch subcommand has its own --cluster-max-distance for rescue proximity. {DEFAULT: 200}",
    )
    parser.add_argument(
        "--no-alt-splice",
        dest="alt_splice",
        action="store_false",
        default=True,
        help="Disable Pass-2 alt-splice clustering (Pass-1 only). {DEFAULT: Pass-2 on}",
    )
    parser.add_argument(
        "-ol",
        "--overlap-length",
        type=int,
        default=249,
        help="Overlap between chomped segments. Genome only! {DEFAULT: 249}",
    )

    subparsers = parser.add_subparsers()
    # The order in which those functions are called define the order in which
    # the subcommands will be displayed.
    subcmd_prepare(subparsers)
    subcmd_diamond(subparsers)
    subcmd_hmmsearch(subparsers)
    subcmd_reporter(subparsers)

    subcmd_align(subparsers)
    subcmd_flexcull(subparsers)
    subcmd_outlier(subparsers)
    subcmd_Merge(subparsers)
    subcmd_Combine(subparsers)
    # Finalize
    subcmd_finalize(subparsers)

    # Makeref
    subcmd_makeref(subparsers)

    # Final wrapper
    subcmd_wrap_final(subparsers)

    # Iterate
    subcmd_iterate(subparsers)

    # Auto
    subcmd_auto(subparsers)

    # Toolset
    subcmd_toolset(subparsers)

    args = parser.parse_args()
    if not hasattr(args, "func"):
        parser.print_help()
        parser.exit()
    # Polars sizes its thread pool once, at import, and otherwise takes every
    # core. Pin it to -p before any stage imports it.
    os.environ["POLARS_MAX_THREADS"] = str(max(1, args.processes))
    _check_required_binaries(args)
    _OPTIONAL_ALIGNERS = {"mafft": "mafft", "clustal": "clustalo"}
    selected_aligner = getattr(args, "align_method", None)
    aligner_binary = _OPTIONAL_ALIGNERS.get(selected_aligner)
    if aligner_binary and not which(aligner_binary):
        print(
            f"WARNING: '{selected_aligner}' was selected as the alignment method, "
            f"but the '{aligner_binary}' binary was not found in PATH. "
            f"Install {aligner_binary} or select a different --align_method (e.g. famsa)."
        )
    # Orthoset is only required for the first run. Merge's second run and
    # reconcile (which always runs as a second run) operate on the flat
    # combined output and don't resolve paths through the orthoset.
    if (
        getattr(args, "needs_orthoset", False)
        and not args.orthoset
        and not getattr(args, "second_run", False)
    ):
        parser.error("the following arguments are required: -os/--orthoset")
    if args.alt_splice:
        os.environ["SAPPHYRE_ALT_SPLICE_CLUSTER"] = "1"
    else:
        os.environ.pop("SAPPHYRE_ALT_SPLICE_CLUSTER", None)
    _log_cli_history(args)
    # Set session verbosity for logv, and the file sink for explicit --log-file
    # (otherwise the sink follows each taxa; see set_taxa_log).
    start_log(args.verbose)
    configure_logging(args)
    result = args.func(args)
    close_shared_pool()
    close_log_file()
    # 0 success, 1 failure, 3 partial failure (2 is argparse's usage error).
    if result is PARTIAL:
        return 3
    return 1 if result is False else 0


if __name__ == "__main__":
    sys.exit(main())
