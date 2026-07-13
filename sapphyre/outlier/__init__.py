import argparse
import os
from shutil import rmtree

from . import (
    blosum,
    cluster_consensus,
    exonfinder,
    genome_resolve,
    hmmfilter,
    internal,
    reads_resolve,
    recover,
)
from ..utils.common import is_genome_by_flag, run_root, expand_input_taxa
from ..utils.checkpoint import ensure_available, seal
from ..utils.timekeeper import KeeperMode, TimeKeeper
from ..utils.core import printv

_PRE_INPUT_FOLDERS = {"trimmed", "align", "coverage/pass"}
_ARCHIVABLE_FOLDERS = {
    "trimmed", "align", "blosum", "hmmfilter", "resolve",
    "internal", "recovered", "exonfinder", "clusters",
}


def main(argsobj):
    """Run the   init   entry point.

    Args:
    ----
        argsobj (Any): Parsed command-line arguments.
    Returns:
    -------
        bool: True when the operation succeeds or condition is met; otherwise False.
    """
    timer = TimeKeeper(KeeperMode.DIRECT)
    debug = 0 if argsobj.debug is None else argsobj.debug
    if debug > 1:
        printv("Debug Mode Enabled, Skipping final resolve.", argsobj.verbose, 0)
    for folder in expand_input_taxa(argsobj.INPUT):
        if not os.path.exists(folder):
            printv(
                "ERROR: All folders passed as argument must exists.", argsobj.verbose, 0
            )
            return

        this_args = vars(argsobj)
        this_args["INPUT"] = folder
        this_args = argparse.Namespace(**this_args)

        is_genome = is_genome_by_flag(folder)

        if argsobj.gene_finding_mode == "prokka":
            return True

        if argsobj.solo:
            script_name = argsobj.solo.lower()
            printv(
                f"Processing: {folder}\nRunning {argsobj.solo} in isolation.",
                argsobj.verbose,
            )
            default_path = {
                "blosum": (
                    (
                        "align"
                        if argsobj.gene_finding_mode in {"map", "multi", "exonfinder"}
                        else "trimmed"
                    ),
                    blosum.main,
                ),
                "hmmfilter": ("blosum", hmmfilter.main),
                "resolve": (
                    "blosum",
                    genome_resolve.main,
                ),
                "exonfinder": ("resolve", exonfinder.main),
                "clusters": ("exonfinder", cluster_consensus.main),
                "assembly": ("blosum", reads_resolve.main),
                "internal": ("resolve", internal.main),
                "recover": ("internal", recover.main),
            }
            from_folder, script = default_path[script_name]

            if script_name == "blosum":
                script(this_args, is_genome, from_folder)
            else:
                script(this_args, from_folder)

        else:
            printv(f"Processing: {folder}", argsobj.verbose)
            orthoset_root = run_root(folder, argsobj.orthoset)
            rmtree(os.path.join(orthoset_root, "outlier"), ignore_errors=True)

            archive_enabled = getattr(argsobj, "archive_checkpoints", True)

            def _folder_path(name):
                if name in _PRE_INPUT_FOLDERS:
                    return os.path.join(orthoset_root, *name.split("/"))
                return os.path.join(orthoset_root, "outlier", name)

            consumed_folders = []

            def _mark_consumed(name):
                if name in _ARCHIVABLE_FOLDERS and name not in consumed_folders:
                    consumed_folders.append(name)

            def _seal_consumed_folders():
                for name in consumed_folders:
                    seal(_folder_path(name), archive_enabled)

            if argsobj.gene_finding_mode in {"exonfinder", "map"}:
                from_folder = "coverage/pass"
                if not os.path.exists(os.path.join(orthoset_root, from_folder)):
                    from_folder = "align"
            elif argsobj.gene_finding_mode in {"map", "multi"}:
                from_folder = "align"
            else:
                from_folder = "trimmed"

            ensure_available(_folder_path(from_folder))

            if argsobj.force_blosum or (
                not argsobj.skip_blosum
                and argsobj.gene_finding_mode not in {"exonfinder", "multi"}
            ):
                printv("Blosum62 Outlier Removal.", argsobj.verbose)
                blosum_passed = blosum.main(this_args, is_genome, from_folder)
                if not blosum_passed:
                    print()
                    print(argsobj.formathelp())
                    return
                _mark_consumed(from_folder)
                from_folder = "blosum"

            if argsobj.gene_finding_mode in {"mapreads", "mapmulti"}:
                _seal_consumed_folders()
                continue

            if argsobj.gene_finding_mode == "map":
                printv("Filtering Using Hmmsearch Scores.", argsobj.verbose)
                if not hmmfilter.main(this_args, from_folder):
                    print()
                    print(argsobj.formathelp())
                    return
                _mark_consumed(from_folder)
                from_folder = "hmmfilter"
                _seal_consumed_folders()
                continue

            elif is_genome:
                printv("Detecting and Resolving Ambiguous Regions.", argsobj.verbose)
                resolve_passed = genome_resolve.main(this_args, from_folder)
                if not resolve_passed:
                    print()
                    print(argsobj.formathelp())
                    return
                _mark_consumed(from_folder)
                from_folder = "resolve"

                printv("Recovering Missing Exons (ExonFinder).", argsobj.verbose)
                if not exonfinder.main(this_args, from_folder):
                    print()
                    print(argsobj.formathelp())
                    return
                _mark_consumed(from_folder)
                from_folder = "exonfinder"

                if argsobj.gene_finding_mode not in {"exonfinder", "multi"}:
                    printv("Filtering Clusters.", argsobj.verbose)
                    if not cluster_consensus.main(this_args, from_folder):
                        print()
                        print(argsobj.formathelp())
                        return
                    _mark_consumed(from_folder)
                    from_folder = "clusters"
            else:
                printv("Detecting and Resolving Ambiguous Regions.", argsobj.verbose)
                resolve_passed = reads_resolve.main(this_args, from_folder)
                if not resolve_passed:
                    print()
                    print(argsobj.formathelp())
                _mark_consumed(from_folder)
                from_folder = "resolve"

                printv("Removing Gross Consensus Disagreements.", argsobj.verbose)
                if not internal.main(this_args, from_folder):
                    print()
                    print(argsobj.formathelp())
                _mark_consumed(from_folder)
                from_folder = "internal"

                printv("Recovering lost reads.", argsobj.verbose)
                if not recover.main(this_args, from_folder):
                    print()
                    print(argsobj.formathelp())
                _mark_consumed(from_folder)
                from_folder = "recovered"

            _seal_consumed_folders()

    printv(f"Took {timer.differential():.2f} seconds overall.", argsobj.verbose)

    return True


if __name__ == "__main__":
    MSG = "Cannot be called directly, please use the module:\nsapphyre OutlierCheck"
    raise RuntimeError(
        MSG,
    )
