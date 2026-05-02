import argparse
import json
import os
import shutil
from glob import glob
import gc

from .utils.common import get_orthoset, hits_db_path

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


def _scan_iteration_root(orthoset_root, orthoset):
    """Return the next iteration index a pipeline run would write to.

    Iterations live at ``<taxa>/<orthoset>/iteration<N>/`` and are
    "advanced" when iterate completes and writes
    ``iteration<N>/iterate/<orthoset>``.  The next pipeline run targets:
      - ``max_n + 1`` when the latest iteration<N>/ already has the
        iterate marker (advance to a fresh iteration)
      - ``max_n`` when the latest iteration<N>/ exists but has no marker
        (refresh the in-progress iteration)
      - ``0`` when no iteration<N>/ folders exist yet

    Returning the *next target* (not the highest existing index) is the
    semantic ``--iterate N`` actually wants to compare against:
    ``--iterate 2`` should do nothing more once the next pipeline run
    would already write into ``iteration2``.

    Args:
    ----
        orthoset_root (Any): Path to <taxa>/<orthoset>.
        orthoset (Any): Value for orthoset.
    Returns:
    -------
        int: Iteration index the next pipeline run would write to.
    """
    if not os.path.isdir(orthoset_root):
        return 0
    max_n = 0
    for folder in os.listdir(orthoset_root):
        if not folder.startswith("iteration"):
            continue
        suffix = folder[len("iteration"):]
        if not suffix.isdigit():
            continue
        if not os.path.isdir(os.path.join(orthoset_root, folder)):
            continue
        max_n = max(max_n, int(suffix))
    if max_n == 0:
        return 0
    marker = os.path.join(orthoset_root, f"iteration{max_n}", "iterate", orthoset)
    if os.path.isdir(marker):
        return max_n + 1
    return max_n


def _clear_target_iterate_markers(input_path, orthoset, target, in_folder=None):
    """Drop ``iteration<target>/iterate/<orthoset>`` markers for every taxa
    found under ``input_path``.

    Without this, re-invoking ``--iterate <target>`` against a tree that
    has already iterated past ``target`` (i.e. ``iteration<target>`` carries
    a marker) would push the pipeline into ``iteration<target+1>``, since
    ``current_iteration_index`` advances when the latest iteration is
    marked complete.  Stripping the marker forces the next pipeline run
    to refresh ``iteration<target>`` instead.

    Args:
    ----
        input_path (Any): Input dir; may be a single taxa or a parent of taxa.
        orthoset (Any): Orthoset name.
        target (Any): The iteration index the user requested via ``--iterate``.
        in_folder (Any): Optional alternate root to search under (matches
            ``get_current_iteration``'s search behaviour).
    """
    if not orthoset:
        return
    base_name = os.path.basename(input_path)
    candidates = [
        os.path.join(in_folder, base_name) if in_folder else None,
        input_path,
    ]
    seen = set()
    for candidate in candidates:
        if not candidate or candidate in seen or not os.path.isdir(candidate):
            continue
        seen.add(candidate)
        # Direct: <candidate>/<orthoset>/iteration<target>/iterate/<orthoset>
        direct_marker = os.path.join(
            candidate, orthoset, f"iteration{target}", "iterate", orthoset
        )
        if os.path.isdir(direct_marker):
            shutil.rmtree(direct_marker, ignore_errors=True)
        # Per-taxon subfolders.
        try:
            entries = os.listdir(candidate)
        except OSError:
            continue
        for item in entries:
            sub_marker = os.path.join(
                candidate, item, orthoset, f"iteration{target}", "iterate", orthoset
            )
            if os.path.isdir(sub_marker):
                shutil.rmtree(sub_marker, ignore_errors=True)


def get_current_iteration(input_path, orthoset, in_folder=None):
    """Return current iteration index for a taxa under the active orthoset.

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
    taxa_candidates = [
        os.path.join(in_folder, base_name) if in_folder else None,
        input_path,
    ]

    current = 0
    for candidate in taxa_candidates:
        if not candidate or not os.path.isdir(candidate):
            continue

        # Iterations now live at <candidate>/<orthoset>/iteration<N>/...
        current = max(
            current, _scan_iteration_root(os.path.join(candidate, orthoset), orthoset)
        )

        # Or under per-taxon subfolders (e.g., datasets/<input>/<taxon>/<orthoset>/iterationN)
        for item in os.listdir(candidate):
            subdir = os.path.join(candidate, item, orthoset)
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

    global_args = {
        k: v for k, v in vars(args).items() if k not in ("config", "start")
    }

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
        # Drop any iteration<target>/iterate/<orthoset> markers first so
        # ``current_iteration_index`` resolves to ``args.iterate`` (refresh)
        # rather than ``args.iterate + 1`` (advance) when the user re-runs
        # ``--iterate N`` against an already-iterated tree.
        for input_path in args.INPUT:
            _clear_target_iterate_markers(
                input_path, args.orthoset, args.iterate, args.in_folder
            )

        # ``get_current_iteration`` returns the iteration index the next
        # pipeline run would write into (0 if nothing exists yet).  A fresh
        # taxa still targets iteration1, so floor at 1 before subtracting
        # to keep the cycle count from over-running by one on first runs.
        iteration_remaining = {
            input_path: max(
                0,
                args.iterate
                - max(
                    1,
                    get_current_iteration(
                        input_path, args.orthoset, args.in_folder
                    ),
                ),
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
            if script != "iterate":
                print(f"\nExecuting: {script.title()}")
            this_args = global_args.copy()
            this_args.update(sargs)
            this_args["INPUT"] = list(active_inputs)

            # Genome iteration source is auto-detected from the on-disk
            # iteration<N> structure now; orthoset_input stays as the
            # original orthoset library path.

            # (arg_attr, target_key, value_is_true_literal)
            _arg_overrides = [
                ("overwrite", "overwrite", True),
                ("purge", "purge", True),
                ("required_coverage_percent", "required_coverage_percent", None),
                ("merge_log", "cluster_log_output", None),
                ("famsa_threads", "famsa_threads", None),
                ("disable_column_cull", "disable_column_cull", True),
                ("blacklist", "blacklist", None),
                ("whitelist", "whitelist", None),
                ("input_type", "input_type", None),
                ("force_blosum", "force_blosum", True),
            ]
            _args_dict = vars(args)
            for _arg_attr, _target_key, _literal in _arg_overrides:
                _val = _args_dict.get(_arg_attr)
                if _val and _target_key in this_args:
                    this_args[_target_key] = True if _literal is True else _val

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
