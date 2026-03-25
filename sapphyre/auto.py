import argparse
import json
import os
from glob import glob
import gc

from .utils.common import get_orthoset

from . import rocky
from .__main__ import (
    iterate_args_per_input,
    align_args,
    diamond_args,
    flexcull_args,
    merge_args,
    outlier_args,
    prepare_args,
    reporter_args,
    hmmsearch_args,
    iterate_args,
)
from .utils.timekeeper import KeeperMode, TimeKeeper
from . import iterate


def get_args(arg_function):
    """Register CLI arguments for get.

    Args:
    ----
        arg_function (Any): Function that registers CLI arguments on a parser.
    Returns:
    -------
        Any: Computed result for get args.
    """
    parser = argparse.ArgumentParser()
    arg_function(parser)
    variables = {}
    for action in parser._actions:
        if action.dest != "help":
            variables[action.dest] = action.default

    return variables


def _scan_iteration_root(root_path, orthoset):
    """Scan iteration root.

    Args:
    ----
        root_path (Any): Path to root.
        orthoset (Any): Value for orthoset.
    Returns:
    -------
        Any: Computed result for  scan iteration root.
    """
    if not os.path.isdir(root_path):
        return 0
    current = 0
    for folder in os.listdir(root_path):
        if folder.startswith("iteration"):
            suffix = folder[len("iteration") :]
            if suffix.isdigit() and os.path.exists(
                os.path.join(root_path, folder, "iterate", orthoset)
            ):
                current = max(current, int(suffix))
    return current


def get_current_iteration(input_path, orthoset, in_folder=None):
    """Return current iteration.

    Args:
    ----
        input_path (Any): Input path.
        orthoset (Any): Value for orthoset.
        in_folder (Any): Directory containing in.
    Returns:
    -------
        Any: Computed result for get current iteration.
    """
    base_name = os.path.basename(input_path)
    candidates = [
        os.path.join(in_folder, base_name) if in_folder else None,
        input_path,
    ]

    current = 0
    for candidate in candidates:
        if not candidate or not os.path.isdir(candidate):
            continue

        # Iterations may live directly under the candidate
        current = max(current, _scan_iteration_root(candidate, orthoset))

        # Or under per-taxon subfolders (e.g., datasets/<input>/<taxon>/iterationN)
        for item in os.listdir(candidate):
            subdir = os.path.join(candidate, item)
            if os.path.isdir(subdir):
                current = max(current, _scan_iteration_root(subdir, orthoset))

    return current


def main(args):
    """Run the auto entry point.

    Args:
    ----
        args (Any): Parsed command-line arguments.
    Returns:
    -------
        bool: True when the operation succeeds or condition is met; otherwise False.
    """
    gfm = args.gene_finding_mode
    default_config = {
        "prepare": get_args(prepare_args),
        "diamond": get_args(diamond_args),
        "hmmsearch": get_args(hmmsearch_args),
        "reporter": get_args(reporter_args),
        "align": get_args(align_args),
        "flexcull": get_args(flexcull_args),
        # "motif": get_args(motif_args),
        "outlier": get_args(outlier_args),
        "merge": get_args(merge_args),
        "iterate": get_args(iterate_args),
    }

    config = default_config
    if args.config and not os.path.exists(args.config):
        print("Config file does not exist.")
        choice = input("Generate template or run default? (g/r): ")
        if choice.lower() == "g":
            print("Generating config file...")
            with open(args.config, "w") as f:
                json.dump(default_config, f, indent=4)
            return True
    elif args.config:
        with open(args.config) as f:
            config = json.load(f)

    start_script = args.start.title()

    global_args = vars(args)
    global_args.pop("config")
    global_args.pop("start")

    scripts = list(config.keys())
    if start_script.lower() not in scripts:
        options = ", ".join(scripts)
        print(
            f"{start_script} is not a valid start script. Please choose from: ({options})",
        )
        return False

    time = TimeKeeper(KeeperMode.DIRECT)

    iteration_count = 1
    iteration_rounds = 0
    iteration_remaining = None
    if args.iterate > 0 and args.gene_finding_mode != "normal":
        iteration_remaining = {
            input_path: max(
                0,
                args.iterate
                - get_current_iteration(input_path, args.orthoset, args.in_folder),
            )
            for input_path in args.INPUT
        }
        iteration_rounds = max(iteration_remaining.values(), default=0)
        iteration_count = iteration_rounds + 1

    for iteration_i in range(iteration_count):
        is_final_iteration = iteration_i >= iteration_rounds
        if iteration_remaining is None:
            active_inputs = args.INPUT
        elif is_final_iteration:
            active_inputs = args.INPUT
        else:
            active_inputs = [
                p for p, remaining in iteration_remaining.items() if remaining > 0
            ]

        scripts_to_run = scripts[scripts.index(start_script.lower()) :]

        for script in scripts_to_run:
            if gfm == "map" and (script == "merge" or script == "flexcull"):
                continue
            elif gfm == "prokka" and (script == "outlier" or script == "flexcull"):
                continue
            elif gfm in {"multi", "exonfinder"} and script == "flexcull":
                if gfm == "exonfinder":
                    break
                continue
            elif gfm in {"mapmulti", "mapreads"} and script == "hmmsearch":
                continue
            sargs = config.get(script, {})
            if script not in ("motif", "iterate"):
                print(f"\nExecuting: {script.title()}")
            this_args = global_args.copy()
            this_args.update(sargs)
            this_args["INPUT"] = list(active_inputs)

            if args.iterate > 0:
                this_args["orthoset_input"] = "iterate"  # Dynamic

            if args.overwrite:
                if "overwrite" in this_args:
                    this_args["overwrite"] = True

            if args.purge:
                if "purge" in this_args:
                    this_args["purge"] = True

            if args.required_coverage_percent:
                if "required_coverage_percent" in this_args:
                    this_args["required_coverage_percent"] = (
                        args.required_coverage_percent
                    )

            if args.merge_log:
                if "cluster_log_output" in this_args:
                    this_args["cluster_log_output"] = args.merge_log

            if args.aligner_threads:
                if "aligner_threads" in this_args:
                    this_args["aligner_threads"] = args.aligner_threads
            if args.disable_column_cull:
                if "disable_column_cull" in this_args:
                    this_args["disable_column_cull"] = True

            if args.blacklist:
                if "blacklist" in this_args:
                    this_args["blacklist"] = args.blacklist

            if args.whitelist:
                if "whitelist" in this_args:
                    this_args["whitelist"] = args.whitelist

            if args.input_type:
                if "input_type" in this_args:
                    this_args["input_type"] = args.input_type

            this_args = argparse.Namespace(**this_args)
            for input_path in list(this_args.INPUT):
                if not os.path.isdir(input_path) or not os.path.exists(input_path):
                    continue

                if args.solo:
                    this_args.INPUT = [input_path]
                elif script == "prepare":
                    this_args.INPUT = input_path
                else:
                    this_args.INPUT = sorted(
                        glob(
                            os.path.join(
                                args.in_folder,
                                *os.path.normpath(input_path).split(os.sep)[1:],
                                "*.fa",
                            ),
                        ),
                    )

                if script == "prepare":
                    from .utils import prepare

                    if not prepare.main(this_args):
                        print("Error in Prepare.")
                    gc.collect()
                elif script == "diamond":
                    from .genomic import diamond as genome_diamond
                    from .reads import diamond as reads_diamond

                    for this_hmm_args, is_genome in iterate_args_per_input(this_args):
                        if is_genome:
                            if not genome_diamond.main(this_hmm_args):
                                print(f"Error: {script} failed.")
                        else:
                            if not reads_diamond.main(this_hmm_args):
                                print(f"Error: {script} failed.")
                    gc.collect()
                elif script == "hmmsearch":
                    from .hmmsearch import main as hmm_main
                    from .hmmsearch import reads as reads_hmmsearch

                    for this_hmm_args, is_genome in iterate_args_per_input(this_args):
                        if is_genome:
                            if not hmm_main(this_hmm_args):
                                print(f"Error: {script} failed.")
                        else:
                            if not reads_hmmsearch.main(this_hmm_args):
                                print(f"Error: {script} failed.")
                    gc.collect()
                elif script == "reporter":
                    from .genomic import reporter as genome_reporter
                    from .reads import reporter as reads_reporter

                    current_orthoset = ""
                    for this_reporter_args, is_genome in iterate_args_per_input(
                        this_args
                    ):
                        orthoset_path = get_orthoset(
                            this_reporter_args.orthoset_input,
                            this_reporter_args.orthoset,
                            this_reporter_args.INPUT,
                        )

                        if orthoset_path != current_orthoset:
                            if rocky.get_pointer("rocks_orthoset_db"):
                                rocky.close_pointer("rocks_orthoset_db")

                            rocky.create_pointer(
                                "rocks_orthoset_db",
                                os.path.join(orthoset_path, "rocksdb"),
                            )
                            current_orthoset = orthoset_path

                        if is_genome:
                            if not genome_reporter.main(this_reporter_args):
                                print(f"Error: reporter failed.")
                        else:
                            if not reads_reporter.main(this_reporter_args):
                                print(f"Error: reporter failed.")

                    if rocky.get_pointer("rocks_orthoset_db"):
                        rocky.close_pointer("rocks_orthoset_db")
                    gc.collect()
                elif script == "align":
                    from .aligner import main

                    for this_align_args, is_genome in iterate_args_per_input(this_args):
                        if not main(this_align_args, is_genome, False):
                            print(this_args.formathelp())
                    gc.collect()
                elif script == "flexcull":
                    from . import flexcull

                    for this_flex_args, is_genome in iterate_args_per_input(this_args):
                        if not flexcull.main(this_flex_args, is_genome):
                            print("Error in FlexCull.")
                    gc.collect()
                # elif script == "motif":
                #     if args.skip_motif:
                #         continue
                #     from . import motif

                #     if not motif.main(this_args):
                #         print("Error in Motif.")
                #     gc.collect()
                elif script == "outlier":
                    from . import outlier

                    if not outlier.main(this_args):
                        print("Error in Outlier.")
                    gc.collect()
                elif script == "merge":
                    from . import consensus_merge

                    if not consensus_merge.main(this_args):
                        print("Error in Merge.")
                    gc.collect()

                elif script == "iterate":
                    if iteration_remaining is not None and not is_final_iteration:
                        print("Executing: Iteration")
                        start_script = "prepare"
                        if not iterate.main(this_args):
                            print("Error in Iterate.")
                        else:
                            for input_path in active_inputs:
                                if iteration_remaining.get(input_path, 0) > 0:
                                    iteration_remaining[input_path] -= 1

    time = time.differential()
    print(f"Took {time:.2f}s overall.")

    return True
