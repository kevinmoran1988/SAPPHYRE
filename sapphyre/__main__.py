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
from shutil import which


class CaseInsensitiveArgumentParser(argparse.ArgumentParser):
    def _parse_known_args(self, arg_strings, *args, **kwargs):
        # Iterate through the subparsers to find the command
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

        # print(arg_strings)
        return super()._parse_known_args(arg_strings, *args, **kwargs)


def subcmd_prepare(subparsers):
    par = subparsers.add_parser(
        "Prepare",
        help="Loads nucleotide sequence files (.fa, .fas, .fasta, .fq, .fastq, *.gz) into a rocksdb database. "
        #"Unique nucleotide sequences stored, with duplicates recorded for later use. "
    )
    par.add_argument("INPUT", help="Path to input directory", action="store")
    prepare_args(par)
    par.set_defaults(func=prepare, formathelp=par.format_help)


def prepare_args(par):
    par.add_argument(
        "-ovw",
        "--overwrite",
        action="store_true",
        help="Overwrite existing rocksdb database.",
    )
    par.add_argument(
        "-sn",
        "--skip_ntrim",
        action="store_true",
        help="Skip ntrim and allow N seqs to pass through.",
    )
    par.add_argument(
        "-skip",
        "--skip_entropy",
        help="Skip entropy calculation.",
        default=False,
        action="store_true",
    )
    par.add_argument(
        "-ml",
        "--minimum_sequence_length",
        default=90,
        type=int,
        help="Minimum length of an input sequence. {DEFAULT: 90}",
    )
    par.add_argument(
        "-cs",
        "--chunk_size",
        default=500000,
        type=int,
        help="Sequences per chunk in database.",
    )
    par.add_argument(
        "-k",
        "--keep_prepared",
        action="store_true",
        help="Outputs a fasta file containing unique sequences into the output taxa directory.",
    )
    par.add_argument(
        "-asm",
        "--assembly",
        action="store_true",
        help="Force dataset as assembly only.",
    )
    par.add_argument(
        "-ol",
        "--overlap_length",
        type=int,
        default=250,
        help="Amount of overlap between chomped segments. Genome only!!! {DEFAULT: 250}",
    )
    par.add_argument(
        "-nr",
        "--no_rename",
        action="store_true",
        default=False,
        help="Disables prepare from renaming headers.",
    )
    par.add_argument(
        "-out",
        "--out",
        type=str,
        default="datasets",
        help="Output directory for processed inputs.",
    )



def prepare(args):
    from . import prepare

    if not prepare.main(args):
        print()
        print(args.formathelp())


def subcmd_diamond(subparsers):
    par = subparsers.add_parser(
        "Diamond",
        help="Uses Diamond to score sequences against a reference orthoset.",
    )
    par.add_argument(
        "INPUT",
        help="Path to input directory",
        action="extend",
        nargs="+",
    )
    diamond_args(par)
    par.set_defaults(func=diamond, formathelp=par.format_help)


def diamond_args(par):
    par.add_argument(
        "-ovw",
        "--overwrite",
        action="store_true",
        help="Overwrites existing diamond.tsv.",
    )
    par.add_argument(
        "-alm",
        "--align_method",
        choices=["clustal", "mafft", "famsa"],
        default="famsa",
        help="Alignment method. {DEFAULT: famsa}",
    )
    par.add_argument(
        "-ot",
        "--overwrite_top",
        action="store_true",
        help="Overwrite top reference alignment files.",
    )
    par.add_argument(
        "-sr",
        "--skip_realign",
        action="store_true",
        help="Skip realigning top references.",
    )
    par.add_argument(
        "-s",
        "--sensitivity",
        choices=["fast", "sensitive", "mid", "more", "very", "ultra"],
        default="more",
        help="Diamond sensitivity. {DEFAULT: more}",
    )
    par.add_argument(
        "-gsf",
        "--genome_score_filter",
        type=float,
        default=200,
        help="Minimum score for assembly and genomic hits to be used to calculate top hits. Genome and assembly only!!! {DEFAULT: 200}",
    )
    par.add_argument(
        "-e",
        "--evalue",
        type=int,
        default=6,
        help="Diamond hit evalue threshold. {DEFAULT: 6}",
    )
    par.add_argument(
        "-t",
        "--top",
        type=int,
        default=20,
        help="Diamond will record hits within the set percentage of the top hit for a sequence. {DEFAULT: 20}",
    )
    par.add_argument(
        "-tr",
        "--top-ref",
        type=int,
        default=10,
        help="How many references are sampled. We recommend lowering this number if you have a broadly sampled reference set with few closely related species. {DEFAULT: 10}",
    )
    par.add_argument(
        "-ip",
        "--internal-percent",
        type=float,
        default=0.3,
        help="Percentage of overlap required to constitute an internal overlap kick. {DEFAULT: 0.3}",
    )


def diamond(args):
    from . import diamond

    if not diamond.main(args):
        print()
        print(args.formathelp())


def subcmd_reporter(subparsers):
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
    par.set_defaults(func=reporter, formathelp=par.format_help)


def reporter_args(par):
    par.add_argument(
        "-bp",
        "--minimum_bp",
        type=int,
        default=30,
        help="Amount of bp required after trim to retain sequence. {DEFAULT: 30}",
    )
    par.add_argument(
        "--gene_list_file",
        type=str,
        default=None,
        help="Path to a txt file containing target genes for processing. Processes all genes in the input folder if not specified.",
    )
    par.add_argument(
        "-k",
        "--keep_output",
        action="store_true",
        default=False,
        help="Stops reporter from overwriting output.",
    )

def subcmd_hmmsearch(subparsers):
    par = subparsers.add_parser(
        "Hmmsearch",
        help="Uses HMMER to scores Diamond hits against a HMM produced from top references.",
    )
    par.add_argument(
        "INPUT",
        help="Path to input directory",
        action="extend",
        nargs="+",
    )
    hmmsearch_args(par)
    par.set_defaults(func=hmmsearch, formathelp=par.format_help)

def hmmsearch_args(par):
    par.add_argument(
        "-ovw",
        "--overwrite",
        action="store_true",
        help="Overwrite existing files.",
    )
    par.add_argument(
        "--full",
        action="store_true",
        help="Pass the full parent sequence to hmmsearch.",
    )
    par.add_argument(
        "-et",
        "--evalue_threshold",
        type=int,
        default=5,
        help="Magnitude evalue threshold for rescue. Genome only!!! {DEFAULT: 5}",
    )
    par.add_argument(
        "-em",
        "--edge_margin",
        type=int,
        default=50,
        help="Max distance for expanding cluster for search. Genome only!!! {DEFAULT: 50}",
    )

def hmmsearch(args):
    from . import hmmsearch

    if not hmmsearch.main(args):
        print(args.formathelp())

def reporter(args):
    from . import reporter

    mainargs = reporter.MainArgs(
        args.verbose,
        args.processes,
        args.debug,
        args.INPUT,
        args.orthoset_input,
        args.orthoset,
        args.compress,
        args.minimum_bp,
        args.gene_list_file,
        args.keep_output,
        args.table
    )
    if not reporter.main(mainargs):
        print(args.formathelp())


def subcmd_outlier(subparsers):
    par = subparsers.add_parser(
        "outlier",
        help="A bundle of scripts used to remove outlier sequences from aligned MSAs prior to assembly. ",
    )
    par.add_argument("INPUT", help="Path to taxa", action="extend", nargs="+")
    outlier_args(par)
    par.set_defaults(func=outlier, formathelp=par.format_help)

    #"Blosum: Calculates Blosum62 distance matrixes which are used to remove outliers past a threshold. "
    #"Splice: Scans for intron-exon boundaries and calculates splices. {Genome Only!!!} "
    #"Assembly: Generates a candidate consensus, checks for regions of ambiguity, and uses simple assembly methods to determine which option (if any) is superior. {Reads only!!!}"
    #"Hmmfilter: Uses hmmsearch scores to determine best mapped contig from an assembly. {Assembly Only!!!}"
    #"Internal: Generates a candidate consensus which is used to remove sequences which grossly disagree. {Reads Only!!!} " 
    #"Cluster: Clusters sequences based on ID and direction and then uses a PSSM to assign each a score which is used to evaluate fit. {Genome Only!!!}"
    #"Recover: Checks that sequences kicked by Blosum don't cleanly merge into our candidate consensus. These are false positive kicks. {Reads Only!!!} ",


def outlier_args(par):
    # Globally used args
    par.add_argument(
        "-s",
        "--solo",
        choices=["blosum", "splice", "assembly", "hmmfilter", "internal", "cluster", "recover"],
        default=None,
        help="Run one of the individual outlier sub-modules.",
    )
    par.add_argument(
        "-nd",
        "--no_dupes",
        default=False,
        action="store_true",
        help="Don't use prepare and reporter dupe counts in consensus generation.",
    )
    # Blosum args
    par.add_argument(
        "-ccp",
        "--col-cull-percent",
        type=float,
        default=0.33,
        help="Minimum percentage of data required not to ignore column during blosum distance comparison. {DEFAULT: 0.33}",
    )
    par.add_argument(
        "-refcp",
        "--ref-gap-percent",
        type=float,
        default=0.5,
        help="Minimum percent of non-gap characters in a reference sequence after cull to keep it. {DEFAULT: 0.5}",
    )
    par.add_argument(
        "-refmp",
        "--ref-min-percent",
        type=float,
        default=0.33,
        help="Minimum percent of references required after reference kick. {DEFAULT: 0.33}",
    )
    par.add_argument(
        "-imp",
        "--index_group_min_bp",
        type=int,
        default=10,
        help="Minimum bp for index group after column cull in blosum. {DEFAULT: 10}",
    )
    par.add_argument(
        "-rpc",
        "--rescue_passing_cluster",
        type=float,
        default=0.5,
        help="Minimum percent of passing candidates in a cluster to rescue kicked sequences in blosum. {DEFAULT: 0.5}",
    )
    par.add_argument(
        "-rcp",
        "--rescue_consensus_percent",
        type=float,
        default=0.8,
        help="Minimum percent of matching columns of a sequence to the candidate consensus to rescue in blosum. {DEFAULT: 0.8}."
    )
    par.add_argument(
        "-t",
        "--threshold",
        type=float,
        default=200,
        help="Percent scaling IQR in upper bound calculation in blosum.{DEFAULT: 200}",
    )
    par.add_argument(
        "-tct",
        "--true_cluster_threshold",
        help="Largest distance between two ids to be considered in the same cluster for id based clustering. {DEFAULT: 100}",
        type=int,
        default=100,
    )
    #Hmmfilter args
    par.add_argument(
        "-moh",
        "--min_overlap_hmmfilter",
        type=float,
        default=0.6,
        help="Minimum overlap percent between reads to constitute and internal kick in hmmfilter. {DEFAULT: 0.6}",
    )
    par.add_argument(
        "-hc",
        "--hmmfilter_consensus",
        default=0.65,
        type=float,
        help="Threshold for selecting a consensus bp in hmmfilter. {DEFAULT: 0.65}",
    )
    par.add_argument(
        "-mcp",
        "--matching_consensus_percent",
        help="Minimum percent of similar columns required for candidates to match the consensus in hmmfilter. {DEFAULT: 0.3}",
        type=float,
        default=0.3,
    )
    par.add_argument(
        "-sdi",
        "--score_diff_internal",
        type=float,
        default=1.15,
        help="Minimum score difference between reads for hmmfilter internal overlap filter. {DEFAULT: 1.15}",
    )
    # Cluster consensus args
    par.add_argument(
        "-cor",
        "--cluster_overlap_requirement",
        help="Overlap requirement to compare clusters in cluster consensus for genomic data. {DEFAULT: 0.5}",
        type=float,
        default=0.5,
    )
    # Excise args
    par.add_argument(
        "-ec",
        "--excise_consensus",
        default=0.75,
        type=float,
        help="Consensus threshold for read assembly and excise. {DEFAULT: 0.75}",
    )
    par.add_argument(
        "-ead",
        "--excise_allowed_distance",
        default=0,
        type=int,
        help="# of bp a read is allowed to deviate from a resolving contig in excise. {DEFAULT: 0}",
    )
    par.add_argument(
        "-ema",
        "--excise_minimum_ambig",
        default=7,
        type=int,
        help="Minimum ambigous characters for excise to consider a region for assembly. {DEFAULT: 7}",
    )
    par.add_argument(
        "-erm",
        "--excise_rescue_match",
        default=0.75,
        type=float,
        help="Minimum percent of matching characters to the references a read must have for it to be rescued in excise. {DEFAULT: .75}",
    )
    par.add_argument(
        "-etc",
        "--excise_trim_consensus",
        default=0.85,
        type=float,
        help="Minimum percent of allowable X characters in edge trim for genomic splice. {DEFAULT: .85}",
    )
    # Internal Args
    par.add_argument(
        "-md",
        "--minimum-depth",
        type=int,
        default=5,
        help="Minimum depth for choosing a character in the consensus sequence in internal. {DEFAULT: 5}"
    )
    par.add_argument(
        "-mcl",
        "--minimum-candidate-length",
        type=int,
        default=5,
        help="Minimum length a candidate region must have to be compared to the consensus in internal. {DEFAULT: 5}."
    )
    par.add_argument(
        "-mco",
        "--minimum-candidate-overlap",
        type=int,
        default=5,
        help="Minimum overlap necessary to enable the distance check between a candidate region and the consensus in internal. {DEFAULT: 5}"
    )
    par.add_argument(
        "-ict",
        "--internal_consensus_threshold",
        type=float,
        default=0.67,
        help="Minimum ratio for choosing a character in the consensus sequence in internal. {DEFAULT: 0.67}",
    )  
    par.add_argument(
        "-idt",
        "--internal_distance_threshold",
        type=float,
        default=0.075,
        help="Maximum allowable ratio of distance/len for a candidate and the consensus sequence in internal. {DEFAULT: 0.075}",
    ) 
    par.add_argument(
        "-ictn",
        "--internal_consensus_threshold_nt",
        type=float,
        default=0.65,
        dest="internal_consensus_threshold_nt",
        help="Minimum ratio for choosing a character in the consensus sequence in the nt run of internal. {DEFAULT: 0.65}",
    )  
    par.add_argument(
        "-idtn",
        "--internal_distance_threshold_nt",
        type=float,
        default=0.075,
        dest="internal_distance_threshold_nt",
        help="Maximum allowable ratio of distance/len for a candidate and the consensus sequence in the nt run of internal. {DEFAULT: 0.075}",
    )


def outlier(argsobj):
    from . import outlier

    if not outlier.main(argsobj):
        print()
        print(argsobj.formathelp())


def subcmd_Merge(subparsers):
    par = subparsers.add_parser(
        "Merge",
        help="Generates contigs from overlapping reads using a candidate consensus.",
    )
    par.add_argument(
        "INPUT",
        help="Path to input directory",
        action="extend",
        nargs="+",
    )
    merge_args(par)
    par.set_defaults(func=Merge, formathelp=par.format_help)


def merge_args(par, second_run_default=False, ignore_overlap_default=False, skip_second_run=False):
    if not skip_second_run:
        par.add_argument(
            "-sr",
            "--second_run",
            action="store_true" if second_run_default == False else "store_false",
            default=second_run_default,
            help="Enable second run logic.",
        )
    par.add_argument(
        "-io",
        "--ignore_overlap_chunks",
        action="store_true" if ignore_overlap_default == False else "store_false",
        default=ignore_overlap_default,
        help="Ignore overlapping chunks and merge all candidates for a reference taxon.",
    )
        
    par.add_argument(
        "-clo",
        "--cluster_log_output",
        type=str,
        default=None,
        help="Path to cluster log output file.",
    )
    par.add_argument(
        "-cmc",
        "--cluster_min_coverage",
        type=float,
        default=0.5,
        help="Minimum coverage required for a cluster to be processed in the merge.",
    )
    par.add_argument(
        "-min",
        "--min_count",
        type=int,
        default=0,
        help="Minimum nodes (dupes inclusive) required in a contig sequence.",
    )
    par.add_argument(
        "-sm",
        "--special_merge",
        action="store_true",
        help="Enable special merge.",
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
        "--consensus_threshold",
        type=float,
        default=0.75,
        help="Consensus Merge threshold. {DEFAULT: 0.75}"
    )
    par.add_argument(
        "-mc",
        "--majority_count",
        type=int,
        default=4,
        help="Minimum present candidates to trigger majority. {DEFAULT: 4}",
    )


def Merge(args):
    if args.second_run:
        from . import merge
    else:
        from . import consensus_merge as merge

    if not merge.main(args):
        print()
        print(args.formathelp())


def subcmd_Combine(subparsers):
    dsc = (
        "Initial Multi-taxa MSA Construction: Merges AA and NT data files across "
        "multiple taxa into a single AA and NT pair per gene."
    )
    par = subparsers.add_parser("Combine", help=dsc, description=dsc)
    par.add_argument("INPUT", help="Paths of directories.", action="extend", nargs="+")
    combine_args(par)
    par.set_defaults(func=Combine, formathelp=par.format_help)

def combine_args(par):
    par.add_argument(
        "-pd",
        "--prepend-directory",
        action="store",
        type=str,
        dest="DIRECTORY",
        help="Prepend DIRECTORY to the list of INPUT.",
    )
    par.add_argument(
        "-out",
        "--output-directory",
        type=str,
        required=True,
        help="Target directory for merged output. (Example: MergedGenes)",
    )

def Combine(args):
    from . import combine

    if not combine.main(args):
        print()
        print(args.formathelp())


def subcmd_align(subparsers):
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
    par.set_defaults(func=align, formathelp=par.format_help)


def align_args(par, second_run_default=False, align_method_default="clustal"):
    par.add_argument(
        "-sr",
        "--second_run",
        action="store_true" if second_run_default == False else "store_false",
        default=second_run_default,
        help="Enable second run logic",
    )
    par.add_argument(
        "-alm",
        "--align_method",
        choices=["clustal", "famsa", "mafft", "base", "frags"],
        default=align_method_default,
        help="Alignment method to use. {DEFAULT: famsa}",
    )
    par.add_argument(
        "-ovw",
        "--overwrite",
        action="store_true",
        help="Overwrite existing files.",
    )


def align(args):
    from . import align

    if not align.main(args):
        print()
        print(args.formathelp())


def subcmd_flexcull(subparsers):
    par = subparsers.add_parser(
        "FlexCull",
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
    par.set_defaults(func=flexcull, formathelp=par.format_help)


def flexcull_args(par):
    par.add_argument(
        "-out",
        "--output",
        type=str,
        default="trimmed",
        help="Output Directory.",
    )
    par.add_argument(
        "-bmp",
        "--blosum_max_percent",
        type=float,
        default=0.4,
        help="Maximum percentage of blosum matches allowed in a matching window. {DEFAULT: 0.4}",
    )
    par.add_argument(
        "-aa",
        "--amino-acid",
        type=str,
        default="align",
        help="AA Folder Name.",
    )
    par.add_argument(
        "-nt",
        "--nucleotide",
        type=str,
        default="nt_aligned",
        help="NT Folder Name.",
    )  #
    par.add_argument(
        "-bs",
        "--blosum_strictness",
        choices=["exact", "strict", "lax"],
        default="exact",
        help="Blosum strictness setting. {DEFAULT: exact}",
    )
    par.add_argument(
        "-mm",
        "--mismatches",
        type=int,
        default=2,
        help="Mismatches allowed per trim.",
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
        "--column_cull",
        type=float,
        default=0.0,
        help="Percentage of references that must contain data in this column. {DEFAULT: 0.0}",
    )
    par.add_argument(
        "-gt",
        "--gap_threshold",
        type=float,
        default=0.50,
        help="Percentage of references which must contain a gap to allow a gap match. {DEFAULT: 0.50}",
    )
    par.add_argument(
        "-bp",
        "--base-pair",
        type=int,
        default=15,
        help="Minimum bp after cull to retain sequence. {DEFAULT: 15}",
    )
    par.add_argument(
        "-kc",
        "--keep_codons",
        action="store_true",
        default=False,
        help="Disables stop codon inner cull.",
    )


def subcmd_motif(subparsers):
    par = subparsers.add_parser(
        "Motif",
        help="Searches for motifs in the input sequences.",
    )
    par.add_argument(
        "INPUT",
        help="Path to input directory",
        action="extend",
        nargs="+",
    )
    motif_args(par)
    par.set_defaults(func=motif, formathelp=par.format_help)


def motif_args(par):
    par.add_argument(
        "--force",
        action="store_true",
        help="Force motif to run.",
    )


def motif(args):
    from . import motif

    if not motif.main(args):
        print()
        print(args.formathelp())

def flexcull(args):
    from . import flexcull

    flexargs = flexcull.MainArgs(
        args.verbose,
        args.processes,
        args.debug,
        args.INPUT,
        args.output,
        args.amino_acid,
        args.nucleotide,
        args.matches,
        args.base_pair,
        args.compress,
        args.gap_threshold,
        args.mismatches,
        args.column_cull,
        args.blosum_strictness,
        args.orthoset,
        args.orthoset_input,
        args.keep_codons,
        args.blosum_max_percent,
    )
    if not flexcull.main(flexargs):
        print()
        print(args.formathelp())


def finalize(args):
    from . import finalize

    if not finalize.main(args):
        print(args.formathelp())


def subcmd_finalize(subparsers):
    par = subparsers.add_parser(
        "Finalize",
        help="Contains a handful of useful functions to finalize a dataset and prepare it for analysis. "
        #"Kick taxa: Exclude taxa listed in the --kick_file txt file. "
        #"Kick columns: Removes columns where there is greater than or equal to "
        #"a supplied percentage of gap characters over data characters. Also "
        #"kicks sequences with less than a supplied integer of data characters. "
        #"supplied percentage: -kp, supplied integer: -bp"
        #"Stop codon: Replaces stop characters with X for AA and N for NT. "
        #"Rename taxon: Uses the supplied --names_csv file to replace reference taxon "
        #"names using the taxa id. Renames all ids in col 0 of the csv to col 1"
        #"Sort: Sorts genes based on presence in the supplied target txt file. "
        #"Concat: Merges all the final sequences together into a single fasta file.",
    )

    par.add_argument(
        "INPUT",
        help="Path to input directory",
        action="extend",
        nargs="+",
    )
    par.add_argument(
        "-gk",
        "--gene_kick",
        type=float,
        default=0,
        help="Adjustable value for gene kick.",
    )
    par.add_argument(
        "-k",
        "--kick",
        type=str,
        default=None,
        help="Kicks taxa listed in line seperated file.",
    )
    par.add_argument(
        "-ri",
        "--replace_internals",
        type=str,
        default="?",
        help="Replace internal gaps with supplied character. {DEFAULT: ?}",
    )
    par.add_argument(
        "-t",
        "--target_file",
        type=str,
        default="",
        help="Target file for sorting output genes",
    )
    par.add_argument("-n", "--names_csv", type=str, default="names.csv", help="Percent")
    par.add_argument(
        "-kc",
        "--kick_columns",
        type=float,
        default=0,
        help="Float value of required minimum percentage of non-gap characters in a column. {DEFAULT: 0.5} ",
    )
    par.add_argument(
        "-ma",
        "--max_ambiguities",
        type=float,
        default=1,
        help="Maximum percentage of ambiguities allowed in a sequence. ",
    )
    par.add_argument(
        "-mb",
        "--minimum_bp",
        type=int,
        default=30,
        help="Adjustable value for kick columns. Integer value of minimum base pairs {DEFAULT: 30}",
    )
    par.add_argument(
        "-no-ref",
        "--no-references",
        action="store_true",
        help="Exclude reference sequences from output.",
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
        "-p",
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
        help="Rename reference taxa using names csv file provided.",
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
        help="Root taxa used to start the concatenated aligment"
    )
    par.add_argument(
        "-cov",
        "--coverage",
        type=int,
        default=0,
        help="Minimum coverage percent needed for a sequence to pass the post kick-column filter."
    )
    par.set_defaults(func=finalize, formathelp=par.format_help)


def subcmd_download(sp):
    par = sp.add_parser(
        "download",
        help="Download fastq files from www.ncbi.nlm.nih.gov",
    )
    par.add_argument(
        "INPUT",
        help="Path to the CSV file input",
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
    from .tools import download

    if not download.main(argsobj):
        print()
        print(argsobj.formathelp())


def subcmd_archive(sp):
    par = sp.add_parser("Archive", help="Recursive archiver/unarchiver")  # TODO add me
    par.add_argument(
        "INPUT",
        help="Path to input directory.",
        action="extend",
        nargs="+",
    )
    par.add_argument(
        "-sd",
        "--specific_directories",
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
        "--keep_original",
        default=False,
        action="store_true",
        help="Keep the original file archived.",
    )
    par.set_defaults(func=archive, formathelp=par.format_help)


def archive(argsobj):
    from .tools import archive

    if not archive.main(argsobj):
        print()
        print(argsobj.formathelp())


def subcmd_makeref(sp):
    par = sp.add_parser("Makeref", help="Reference set generation tool.")  # TODO add me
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
        "--skip_splice",
        default=False,
        action="store_true",
        help="Skip splice. Useful for non-orthodb inputs.",
    )
    par.add_argument(
        "-smh",
        "--skip_multi_headers",
        default = False,
        action="store_true",
        help="Skip checking for duplicate headers and appending _# to them.",
    )   
    par.add_argument(
        "-nh",
        "--no_halves",
        default=False,
        action="store_true",
        help="Skip distance checks on the first half and last half of each sequence.",
    )
    par.add_argument(
        "-sf",
        "--skip_deviation_filter",
        default=False,
        action="store_true",
        help="Skip reference deviation filter. (Also skips half checks).",
    )
    par.add_argument(
        "-nt",
        "--nt_input",
        type=str,
        help="Path to NT input.",
        default=None,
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
        "-kg",
        "--kick_genes",
        help="Percentage of taxa required after outlier. {DEFAULT: 0.5}",
        type=float,
        default=0.5,
    )
    par.add_argument(
        "-cp",
        "--cull_percent",
        help="Percentage of non-gap characters required for edge trim (percent of non gap characters >= this arg). {DEFAULT: 0}",
        type=float,
        default=0,
    )
    par.add_argument(
        "-ci",
        "--cull_internal",
        help="Percentage of non-gap characters required internally (percent of non gap characters >= this arg). {DEFAULT: 0}",
        type=float,
        default=0,
    )
    par.add_argument(
        "-ncg",
        "--non_coding_genes",
        type=str,
        help="A new line delimited file containg genes that are allowed to contain stop codons.",  # TODO elaborate why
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
        "-d",
        "--diamond",
        action="store_true",
        help="Generate diamond database.",
        default=False,
    )
    par.add_argument(
        "-all",
        "--all",
        action="store_true",
        help="Run all necessary steps.",
        default=False,
    )
    par.add_argument(
        "-m",
        "--align_method",
        choices=["clustal", "mafft", "famsa"],
        default="famsa",
        help="What alignment method to use. {DEFAULT: famsa}",
    )
    par.add_argument(
        "-s",
        "--set",
        type=str,
        help="Name of the current set being produced/modified.",
    )
    par.add_argument(
        "-od",
        "--orthoset_dir",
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
    from . import makeref

    if not makeref.main(argsobj):
        print()
        print(argsobj.formathelp())


def subcmd_wrap_final(sp):
    par = sp.add_parser("reconcile", help="Wrapper for multi-taxa MSA generation. Merges AA and NT data files across multiple taxa into a "
                        "single AA and NT pair per gene, generates an alignment, and produces final scaffolds.")
    par.add_argument("INPUT", help="Paths of directories.", action="extend", nargs="+")
    combine_args(par)
    align_args(par, True, "frags")
    merge_args(par, True, True, True)
    par.set_defaults(func=wrap_final, formathelp=par.format_help)


def wrap_final(argsobj):
    from . import align, combine, merge

    print("Triggering Combine")
    if not combine.main(argsobj):
        print()
        print(argsobj.formathelp())

    current_args = vars(argsobj)
    current_args["INPUT"] = [argsobj.output_directory]
    next_args = argparse.Namespace(**current_args)

    print("Triggering Align.")
    if not align.main(next_args):
        print()
        print(argsobj.formathelp())

    if argsobj.gene_finding_mode == 0:
        print("Triggering Merge.")
        if not merge.main(next_args):
            print()
            print(argsobj.formathelp())


def subcmd_auto(subparsers):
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
        "-in",
        "--in_folder",
        type=str,
        default="datasets",
        help="Input folder. {DEFAULT: datasets}",
    )
    par.add_argument(
        "-ml",
        "--merge_log",
        type=str,
        default=None,
        help="Overwrites the merge cluster log file with the specified path for all taxa.",
    )
    par.add_argument("-ovw", "--overwrite", action="store_true", help="Overwrite existing files.")
    par.add_argument(
        "-s",
        "--start",
        type=str,
        default="Prepare",
        help="Module to start from. {DEFAULT: Prepare}",
    )
    par.add_argument(
        "--solo",
        action="store_true",
        default=False,
        help="Skip trying to glob *.fa from the input directory.",
    )
    par.add_argument(
        "-sm",
        "--skip_motif",
        action="store_true",
        default=False,
        help="Skip motif.",
    )
    par.add_argument(
        "-c",
        "--config",
        type=str,
        default=None,
        help="Config file to use. If not specified, will use default configuration.",
    )
    par.add_argument(
        "-asm",
        "--assembly",
        action="store_true",
        help="Force prepare to tag datasets as assembly.",
    )
    par.set_defaults(func=auto, formathelp=par.format_help)


def auto(args):
    from . import auto

    if not auto.main(args):
        print()
        print(args.formathelp())


def internal(argsobj):
    from . import internal

    if not internal.main(argsobj):
        print()
        print(argsobj.formathelp())


def subcmd_internal(subparser):
    parser = subparser.add_parser(
        "internal", help="Filter sequences by distance to the consensus sequence."
    )
    parser.add_argument("INPUT", help="Paths of directories.", type=str)
    parser.add_argument(
        "-nd",
        "--no_dupes",
        default=False,
        action="store_true",
        help="Use prepare and reporter dupe counts in consensus generation",
    )
    parser.add_argument(
        "-uci",
        "--uncompress-intermediates",
        default=False,
        action="store_true",
        help="Compress intermediate files",
    )
    parser.add_argument(
        "-out",
        "--output",
        type=str,
        default="internal",
        help="Path to output directory",
    )
    parser.add_argument(
        "-ict",
        "--internal_consensus_threshold",
        type=float,
        default=0.65,
        dest="internal_consensus_threshold",
        help="Minimum ratio for choosing a character in the consensus sequence",
    )
    parser.add_argument(
        "-md",
        "--minimum-depth",
        type=int,
        default=3,
        help="Minium depth for choosing a character in the consensus sequence"
    )
    parser.add_argument(
        "-mcl",
        "--minimum-candidate-length",
        type=int,
        default=5,
        help="Minimum length a candidate region must have to be compared to the consensus"
    )
    parser.add_argument(
        "-mco",
        "--minimum-candidate-overlap",
        type=int,
        default=5,
        help="Minimum overlap necessary to enable the distance check between a candidate region and the consensus"
    )
    parser.add_argument(
        "-idt",
        "--internal_distance_threshold",
        type=float,
        default=0.15,
        dest="internal_distance_threshold",
        help="Maximum allowable ratio of distance/len for a candidate and the consensus sequence.",
    )

    parser.set_defaults(func=internal, formathelp=parser.format_help)

def subcmd_taxonomy_filler(subparser):
    parser = subparser.add_parser(
        "taxonomy_filler", help="Fill in missing taxonomy information from NCBI."
    )
    parser.add_argument("INPUT", help="Input csv or excel file", type=str)
    parser.add_argument(
        "-of",
        "--output_fails",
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
        "--organism_col",
        type=str,
        default="search",
        help="The column in which the organism names are located. Search means try known possibilities.",
    )
    parser.set_defaults(func=taxonomy_filler, formathelp=parser.format_help)

def taxonomy_filler(args):
    from .tools import taxonomy_filler

    if not taxonomy_filler.main(args):
        print()
        print(args.formathelp())

def subcmd_isoform(subparser):
    parser = subparser.add_parser(
        "isoform", help="Isoform filter."
    )
    parser.add_argument("INPUT", help="Input directory", type=str)
    parser.add_argument("OUTPUT", help="Output directory", type=str)
    parser.add_argument(
        "-alm",
        "--align_method",
        choices=["clustal", "mafft", "famsa"],
        default="famsa",
        help="Alignment method.",
    )
    parser.add_argument(
        "-t",
        "--tsv",
        type=str,
        help="TSV Path.",
    )
    parser.set_defaults(func=isoform, formathelp=parser.format_help)


def isoform(args):
    from .tools import isoform

    if not isoform.main(args):
        print()
        print(args.formathelp())

def subcmd_toolset(subparser):
    parser = subparser.add_parser(
        "toolset", help="A set of useful tools developed with integration to the pipeline."
    )
    sub_sub_parser = parser.add_subparsers()

    subcmd_taxonomy_filler(sub_sub_parser)
    subcmd_download(sub_sub_parser)
    subcmd_isoform(sub_sub_parser)
    subcmd_archive(sub_sub_parser)

def main():
    # Check mafft exists
    if not which("mafft"):
        raise FileNotFoundError(
            "MAFFT binary not found in PATH. Verify installation or permissions."
                                )
    # Check clustalo exists
    if not which("clustalo"):
        raise FileNotFoundError(
            "Clustalo binary not found in PATH. Verify installation or permissions."
                                )
    # Check diamond exists
    if not which("diamond"):
        raise FileNotFoundError(
            "Diamond binary not found in PATH. Verify installation or permissions."
                                )
    # Check hmmsearch exist
    if not which("hmmsearch"):
        raise FileNotFoundError(
            "Hmmsearch binary not found in PATH. Verify installation or permissions."
                                )
    
    parser = CaseInsensitiveArgumentParser(
        prog="sapphyre",
        # TODO write me
        description="Order: Prepare, Diamond, Hmmsearch, Reporter, "
        "Align, FlexCull (optional), Outlier, Merge, Reconcile, Finalize",
        epilog="sapphyre  Copyright (C) 2024  Sapphyre Team\n"
        "License GPLv3+: GNU GPL version 3 or later <https://gnu.org/licenses/gpl.html>.\n"
        "This program comes with ABSOLUTELY NO WARRANTY.\n"
        "This is free software, and you are welcome to redistribute it "
        "under certain conditions.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "-c",
        "--compress",
        action="store_false",
        default=True,
        help="Output fasta files as compressed files using gzip. {DEFAULT: True}",
    )
    parser.add_argument(
        "-gfm",
        "--gene_finding_mode",
        type=int,
        default=0,
        help="Alternative logic for gene finding mode. 0 - Normal, 1 - Alternative, 2 - Map Mode",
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
        "-p",
        "--processes",
        type=int,
        default=1,
        help="Number of threads used to call processes. {DEFAULT: 1}",
    )
    parser.add_argument(
        "-oi",
        "--orthoset_input",
        type=str,
        default="orthosets",
        help="Path to directory of Orthosets folder. {DEFAULT: orthosets}",
    )
    parser.add_argument(
        "-os",
        "--orthoset",
        type=str,
        default="Ortholog_set_Mecopterida_v4",
        help="Current Orthoset to be used.",
    )
    parser.add_argument(
        "-cd",
        "--cluster_max_distance",
        type=int,
        default=100,
        help="Max id distance for merging cluster in directional clustering. {DEFAULT: 100}",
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
    subcmd_motif(subparsers)
    subcmd_outlier(subparsers)
    subcmd_internal(subparsers)
    subcmd_Merge(subparsers)
    subcmd_Combine(subparsers)
    # Finalize
    subcmd_finalize(subparsers)

    # Makeref
    subcmd_makeref(subparsers)

    # Final wrapper
    subcmd_wrap_final(subparsers)

    # Auto
    subcmd_auto(subparsers)

    # Toolset
    subcmd_toolset(subparsers)

    args = parser.parse_args()
    if not hasattr(args, "func"):
        parser.print_help()
        parser.exit()
    args.func(args)


if __name__ == "__main__":
    main()
