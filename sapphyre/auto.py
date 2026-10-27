import argparse
import json
import os
import shutil
from glob import glob
import gc
import traceback

from .utils.common import (
    PARTIAL, SEQUENCES_FOLDER_NAME, expand_input_taxa,
    _iteration_has_pipeline_data, get_orthoset, is_genome_by_flag, is_taxon_path,
    set_iteration_target_cap, set_taxa_log,
)
from .utils.core import logerr, reset_elapsed, reset_module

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
from time import time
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
        if action.dest == "help" or action.default is argparse.SUPPRESS:
            continue
        variables[action.dest] = action.default

    return variables


STAGE_OVERRIDES = {
    "prepare": ("min_seq_length",),
    "diamond": ("min_orf",),
}
STAGE_ARG_FUNCTIONS = {
    "prepare": prepare_args,
    "diamond": diamond_args,
}


def apply_stage_overrides(script, args, stage_args):
    """Copy auto flags that belong to one stage onto that stage's arguments.

    Applied by stage name rather than by key, so a config file written before
    the stage gained the setting still takes the flag. An unset flag reaches
    every stage as None through the shared arguments; when the config has no
    value either, the stage's own default is used.
    """
    for key in STAGE_OVERRIDES.get(script, ()):
        value = getattr(args, key, None)
        if value is None:
            value = stage_args.get(key)
        if value is None:
            value = get_args(STAGE_ARG_FUNCTIONS[script])[key]
        stage_args[key] = value
    return stage_args


def _scan_iteration_root(orthoset_root, orthoset):
    """Return the next iteration index a pipeline run would write to.

    iteration<N>/iterate/<orthoset> is the *spec consumed by* iteration<N>
    (the spec lives with the iteration that uses it).  Pipeline targets:
      - ``max_n`` when iteration<max_n>/ exists with only an iterate spec
        (no pipeline output yet) -- the spec is waiting to be consumed.
      - ``max_n + 1`` when iteration<max_n>/ has pipeline data AND
        iteration<max_n + 1>/iterate/<orthoset> already exists (a new
        spec was prepared by the previous iterate, ready to advance).
      - ``max_n`` when iteration<max_n>/ has pipeline data and no
        follow-on spec exists yet (refresh in place).
      - ``0`` when no iteration<N>/ folders exist (caller treats as 1).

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
    iter_dir = os.path.join(orthoset_root, f"iteration{max_n}")
    if not _iteration_has_pipeline_data(iter_dir):
        # Spec-only iteration -- pipeline runs into it next.
        return max_n
    next_spec = os.path.join(
        orthoset_root, f"iteration{max_n + 1}", "iterate", orthoset
    )
    if os.path.isdir(next_spec):
        return max_n + 1
    return max_n


def _prepared_taxa(input_path, in_folder, prepare_out=None):
    """Prepared taxa for ``input_path``: in ``prepare_out`` when this run prepares it, else under ``in_folder``."""
    norm = os.path.normpath(input_path)
    if prepare_out is not None:
        # prepare writes to <out>/<last component of INPUT>
        return glob(os.path.join(prepare_out, os.path.basename(norm), "*.fa"))
    taxa = glob(os.path.join(in_folder, *norm.split(os.sep)[1:], "*.fa"))
    if not taxa:
        # INPUT may itself be the prepared dataset folder (e.g. an absolute path to it)
        taxa = [t for t in glob(os.path.join(input_path, "*.fa"))
                if os.path.isdir(os.path.join(t, SEQUENCES_FOLDER_NAME))]
    return taxa


def _is_genome_input(input_path, in_folder, prepare_out=None):
    """True when every taxon under ``input_path`` is a prepared genome."""
    if is_taxon_path(input_path):
        taxa = [input_path]
    else:
        taxa = _prepared_taxa(input_path, in_folder, prepare_out)
    return bool(taxa) and all(is_genome_by_flag(t) for t in taxa)


def _clear_target_iterate_markers(input_path, orthoset, target, in_folder=None):
    """Drop the ``iteration<target+1>/iterate/<orthoset>`` spec for every
    taxa under ``input_path`` so a re-invocation of ``--iterate <target>``
    refreshes iteration<target> instead of advancing past it.

    Under the new spec-lives-with-consumer layout, the marker that would
    push the pipeline past ``target`` is the *next* iteration's spec
    folder (``iteration<target + 1>/iterate/<orthoset>``).  Removing it
    forces ``current_iteration_index`` back to ``target``.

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
    next_iter = target + 1
    seen = set()
    for candidate in candidates:
        if not candidate or candidate in seen or not os.path.isdir(candidate):
            continue
        seen.add(candidate)
        # Direct: <candidate>/<orthoset>/iteration<target+1>/iterate/<orthoset>
        direct_marker = os.path.join(
            candidate, orthoset, f"iteration{next_iter}", "iterate", orthoset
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
                candidate, item, orthoset,
                f"iteration{next_iter}", "iterate", orthoset,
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


def _run_outcome(attempted_taxa, failed_taxa, failed_inputs):
    """True if nothing failed, PARTIAL if an input that ran still has a taxon
    that never failed (an input that only reached prepare counts as one), else False.
    """
    if not failed_taxa:
        return True
    for ip, taxa in attempted_taxa.items():
        if ip in failed_inputs:
            continue
        if any(t not in failed_taxa for t in taxa or {str(ip)}):
            return PARTIAL
    return False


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
    # Where this run's prepare writes, so later stages look there.
    prepare_out = (config.get("prepare", {}).get("out", args.in_folder)
                   if start_script.lower() == "prepare" else None)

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

    missing_inputs = [p for p in args.INPUT if not os.path.exists(p)]
    if missing_inputs:
        for p in missing_inputs:
            logerr(f"Input path does not exist: {p}")
        if len(missing_inputs) == len(args.INPUT):
            logerr("No valid input found -- nothing to do. Check the input path(s).")
            return False

    start_time = time()

    iteration_count = 1
    iteration_rounds = 0
    iteration_remaining = None
    set_iteration_target_cap(None)
    if args.iterate > 0 and args.gene_finding_mode != "normal":
        # Clamp ``current_iteration_index`` so the pipeline targets
        # iteration<args.iterate> even when higher iteration<M>/ folders
        # with stale pipeline data already exist (e.g. user previously
        # ran ``--iterate 2`` and now re-runs ``--iterate 1`` to refresh
        # iteration1 in place).
        set_iteration_target_cap(args.iterate)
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

    failed_inputs = {}  # input_path -> (script, reason); excluded from later stages
    failed_taxa = {}  # taxon path -> (script, reason); drives the summary count
    failure_tracebacks = {}  # taxon path -> formatted traceback (crash failures only)
    attempted_taxa = {}  # input_path -> taxa a per-taxon stage ran on (empty: prepare only)

    def _record_failure(ip, script, reason, taxa=None, tb=None):
        """Record a failure and decide how much of the run it excludes.
        """
        if taxa:
            for _t in taxa:
                failed_taxa.setdefault(str(_t), (script, reason))
                if tb:
                    failure_tracebacks.setdefault(str(_t), tb)
            return
        failed_inputs.setdefault(ip, (script, reason))
        failed_taxa.setdefault(str(ip), (script, reason))
        if tb:
            failure_tracebacks.setdefault(str(ip), tb)

    def _run_taxon(ip, script, stage_main, stage_args, *extra, whole_input=False):
        """Run one taxon's stage; a False return or a crash excludes only that taxon.

        --solo skips the failed-taxa filter, so there a crash (and a False
        return with ``whole_input``) still fails the whole input, as before.
        """
        taxon = stage_args.INPUT
        try:
            if stage_main(stage_args, *extra):
                return
            logerr(f"Error: {script} failed for {taxon}.")
            _record_failure(
                ip, script, "stage returned failure", None if whole_input else [taxon]
            )
        except Exception as _e:
            if args.solo:
                raise
            logerr(f"Error: {script} crashed for {taxon}")
            _record_failure(
                ip, script, f"{type(_e).__name__}: {_e}", [taxon],
                tb=traceback.format_exc(),
            )
            # Same as the input-wide handler below: don't let this taxon's
            # leaked RocksDB pointers be reused by the next taxon.
            rocky.close_all_pointers()
    for iteration_i in range(iteration_count):
        is_final_iteration = iteration_i >= iteration_rounds
        if iteration_remaining is None or is_final_iteration:
            active_inputs = args.INPUT
        else:
            active_inputs = [
                p for p, remaining in iteration_remaining.items() if remaining > 0
            ]

        # Datasets that failed an earlier stage are excluded from all
        # subsequent stages and iterations.
        active_inputs = [p for p in active_inputs if p not in failed_inputs]

        scripts_to_run = scripts[scripts.index(start_script.lower()) :]

        for script_idx, script in enumerate(scripts_to_run):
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
            # A genome's sequences DB is built once; later rounds have nothing to prepare.
            if script == "prepare" and iteration_i > 0 and all(
                _is_genome_input(p, args.in_folder, prepare_out) for p in active_inputs
            ):
                continue
            sargs = config.get(script, {})
            if script != "iterate":
                print(f"\nExecuting: {script.title()}")
                reset_module()
                reset_elapsed()
            this_args = global_args.copy()
            this_args.update(sargs)
            this_args["INPUT"] = list(active_inputs)

            # Genome iteration source is auto-detected from the on-disk
            # iteration<N> structure now; orthoset_input stays as the
            # original orthoset library path.

            # (arg_attr, target_key, value_is_true_literal)
            _arg_overrides = [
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

            apply_stage_overrides(script, args, this_args)

            if "overwrite" in this_args:
                if args.never_overwrite:
                    this_args["overwrite"] = False
                else:
                    is_start_stage = script_idx == 0
                    this_args["overwrite"] = (
                        args.overwrite if is_start_stage else True
                    )

            if script == "prepare":
                # prepare rebuilds the shared sequences DB on the first
                # iteration only for genomes; reads always rebuild (flags win).
                this_args["first_iteration"] = iteration_i == 0
                this_args["never_overwrite"] = args.never_overwrite

            this_args = argparse.Namespace(**this_args)
            for input_path in list(this_args.INPUT):
                if not os.path.isdir(input_path) or not os.path.exists(input_path):
                    continue

                if input_path in failed_inputs:
                    continue

                if script == "prepare" and iteration_i > 0 and _is_genome_input(input_path, args.in_folder, prepare_out):
                    continue

                reset_elapsed()  # taxa boundary; module total untouched

                set_taxa_log(input_path, args)  # log into this taxa

                if args.solo:
                    this_args.INPUT = [input_path]
                elif script == "prepare":
                    this_args.INPUT = input_path
                elif is_taxon_path(input_path):
                    # Already a taxon -- e.g. a ``*.fa`` glob was passed, or
                    # auto was pointed straight at a taxon folder.  Use it as-is
                    # rather than globbing ``*.fa`` inside it (which would find
                    # nothing / descend wrongly).
                    this_args.INPUT = [input_path]
                else:
                    this_args.INPUT = sorted(_prepared_taxa(input_path, args.in_folder, prepare_out))

                if not args.solo and script != "prepare":
                    if not this_args.INPUT:
                        # Nothing prepared where this stage looks: report it once
                        # rather than skipping silently. Passed as a taxon so the
                        # dataset is not excluded and the run proceeds as before.
                        if str(input_path) not in failed_taxa:
                            logerr(f"Error: {script} found no prepared taxa for {input_path} in {args.in_folder}.")
                            _record_failure(
                                input_path, script, f"no prepared taxa found in {args.in_folder}",
                                [input_path],
                            )
                        continue
                    this_args.INPUT = [
                        t for t in this_args.INPUT if str(t) not in failed_taxa
                    ]
                    if not this_args.INPUT:
                        continue
                ran = attempted_taxa.setdefault(input_path, set())
                if script != "prepare":
                    ran.update(map(str, expand_input_taxa(this_args.INPUT)))

                try:
                    if script == "prepare":
                        from .utils import prepare

                        if not prepare.main(this_args):
                            logerr(f"Error: prepare failed for {input_path}.")
                            _record_failure(input_path, "prepare", "stage returned failure")
                        gc.collect()
                    elif script == "diamond":
                        from .genomic import diamond as genome_diamond
                        from .reads import diamond as reads_diamond

                        for this_hmm_args, is_genome in iterate_args_per_input(this_args):
                            if is_genome:
                                _run_taxon(input_path, script, genome_diamond.main, this_hmm_args)
                            else:
                                _run_taxon(input_path, script, reads_diamond.main, this_hmm_args)
                        gc.collect()
                    elif script == "hmmsearch":
                        from .hmmsearch import main as hmm_main
                        from .hmmsearch import reads as reads_hmmsearch

                        for this_hmm_args, is_genome in iterate_args_per_input(this_args):
                            if is_genome:
                                _run_taxon(input_path, script, hmm_main, this_hmm_args)
                            else:
                                _run_taxon(input_path, script, reads_hmmsearch.main, this_hmm_args)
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

                            # _run_taxon closes every pointer after a crash,
                            # this one included, so reopen it for the next taxon.
                            if (
                                orthoset_path != current_orthoset
                                or not rocky.get_pointer("rocks_orthoset_db")
                            ):
                                if rocky.get_pointer("rocks_orthoset_db"):
                                    rocky.close_pointer("rocks_orthoset_db")

                                # Orthoset DB is created by makeref and only read
                                # from here on — open read_only so concurrent jobs
                                # against the same orthoset don't block.
                                rocky.create_pointer(
                                    "rocks_orthoset_db",
                                    os.path.join(orthoset_path, "rocksdb"),
                                    read_only=True,
                                )
                                current_orthoset = orthoset_path

                            if is_genome:
                                _run_taxon(input_path, "reporter", genome_reporter.main, this_reporter_args)
                            else:
                                _run_taxon(input_path, "reporter", reads_reporter.main, this_reporter_args)

                        if rocky.get_pointer("rocks_orthoset_db"):
                            rocky.close_pointer("rocks_orthoset_db")
                        gc.collect()
                    elif script == "align":
                        from .aligner import main

                        for this_align_args, is_genome in iterate_args_per_input(this_args):
                            _run_taxon(input_path, "align", main, this_align_args, is_genome, False)
                        gc.collect()
                    elif script == "flexcull":
                        from . import flexcull

                        for this_flex_args, is_genome in iterate_args_per_input(this_args):
                            _run_taxon(input_path, "flexcull", flexcull.main, this_flex_args, is_genome)
                        gc.collect()
                    elif script == "outlier":
                        from . import outlier

                        outlier.warn_recover_without_blosum(this_args)
                        # One call per taxon (outlier.main stops at its first
                        # failing taxon); a fresh namespace each time because
                        # outlier.main rewrites its INPUT in place.
                        for taxon in this_args.INPUT:
                            _run_taxon(
                                input_path, "outlier", outlier.main,
                                argparse.Namespace(**{**vars(this_args), "INPUT": taxon}),
                                whole_input=args.solo,
                            )
                        gc.collect()
                    elif script == "merge":
                        from . import consensus_merge

                        def _merge(merge_args):
                            if consensus_merge.main(merge_args):
                                return True
                            if iteration_remaining is None or is_final_iteration:
                                return False
                            # Iterate follows: recording the failure would also
                            # stop iterate for this taxon, so only report it.
                            logerr(f"Error: merge failed for {merge_args.INPUT}.")
                            return True

                        for taxon in this_args.INPUT:
                            _run_taxon(
                                input_path, "merge", _merge,
                                argparse.Namespace(**{**vars(this_args), "INPUT": taxon}),
                                whole_input=args.solo,
                            )
                        gc.collect()

                    elif script == "iterate":
                        if iteration_remaining is not None and not is_final_iteration:
                            print("Executing: Iteration")
                            if not iterate.main(this_args):
                                logerr(f"Error: iterate failed for {input_path}.")
                                _record_failure(
                                    input_path, "iterate", "stage returned failure"
                                )
                            else:
                                start_script = "prepare"  # only on success
                                # Only the current input was advanced by
                                # iterate.main (this_args.INPUT was narrowed
                                # to it), so decrement only its counter.
                                if iteration_remaining.get(input_path, 0) > 0:
                                    iteration_remaining[input_path] -= 1
                except Exception as _e:
                    _reason = f"{type(_e).__name__}: {_e}"
                    logerr(f"Error: {script} crashed for {input_path}")
                    _record_failure(
                        input_path, script, _reason, tb=traceback.format_exc()
                    )
                    # A crashed stage may have left global RocksDB pointers open.
                    # create_pointer is a no-op when the key already exists, so a
                    # leaked pointer would make the NEXT taxa silently reuse this
                    # taxa's databases (wrong-taxa output). Close them defensively.
                    rocky.close_all_pointers()
                    gc.collect()
                    continue

    elapsed = time() - start_time
    print(f"Took {elapsed:.2f}s overall.")

    if failed_taxa:
        print(f"\n{len(failed_taxa)} dataset(s) failed and were excluded:")
        for _p, (_script, _reason) in failed_taxa.items():
            if getattr(args, "log_errors", False) and failure_tracebacks.get(_p):
                logerr(f"  {_p}: failed at {_script}\n{failure_tracebacks[_p].rstrip()}")
            else:
                print(f"  {_p}: failed at {_script} ({_reason})")
        _failure_log = os.path.join(args.in_folder, "logs", "auto_failures.log")
        try:
            os.makedirs(os.path.dirname(_failure_log), exist_ok=True)
            with open(_failure_log, "a") as _fh:
                for _p, (_script, _reason) in failed_taxa.items():
                    _fh.write(f"{_p}\t{_script}\t{_reason}\n")
                    _tb = failure_tracebacks.get(_p)
                    if _tb:
                        _fh.write(_tb if _tb.endswith("\n") else _tb + "\n")
        except OSError as _e:
            print(f"Warning: could not write {_failure_log}: {_e}")

    return _run_outcome(attempted_taxa, failed_taxa, failed_inputs)
