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
from ..utils.common import is_genome_by_flag, run_root
from ..utils.core import log_step, logv, logerr


def main(argsobj):
    """Run the   init   entry point.

    Args:
    ----
        argsobj (Any): Parsed command-line arguments.
    Returns:
    -------
        bool: True when the operation succeeds or condition is met; otherwise False.
    """
    debug = 0 if argsobj.debug is None else argsobj.debug
    if debug > 1:
        logv("Debug Mode Enabled, Skipping final resolve.", level=0)
    for folder in argsobj.INPUT:
        if not os.path.exists(folder):
            logv("ERROR: All folders passed as argument must exists.", level=0)
            return

        this_args = vars(argsobj)
        this_args["INPUT"] = folder
        this_args = argparse.Namespace(**this_args)

        is_genome = is_genome_by_flag(folder)

        if argsobj.gene_finding_mode == "prokka":
            return True

        if argsobj.solo:
            script_name = argsobj.solo.lower()
            logv(f"Processing: {folder}\nRunning {argsobj.solo} in isolation.")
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
            logv(f"Processing: {folder}")
            orthoset_root = run_root(folder, argsobj.orthoset)
            if argsobj.gene_finding_mode in {"exonfinder", "map"}:
                from_folder = "coverage/pass"
                if not os.path.exists(os.path.join(orthoset_root, from_folder)):
                    from_folder = "align"
            elif argsobj.gene_finding_mode in {"map", "multi"}:
                from_folder = "align"
            else:
                from_folder = "trimmed"

            if not os.path.exists(os.path.join(orthoset_root, from_folder)):
                logerr(f"Input folder not found at {os.path.join(orthoset_root, from_folder)}. Please make sure the previous stage (Align/Flexcull) has run for this taxa.")
                return False
            rmtree(os.path.join(orthoset_root, "outlier"), ignore_errors=True)

            if argsobj.force_blosum or (
                not argsobj.skip_blosum
                and argsobj.gene_finding_mode not in {"exonfinder", "multi"}
            ):
                logv("Blosum62 Outlier Removal.")
                blosum_passed = blosum.main(this_args, is_genome, from_folder)
                if not blosum_passed:
                    print()
                    print(argsobj.formathelp())
                    return
                from_folder = "blosum"

            if argsobj.gene_finding_mode in {"mapreads", "mapmulti"}:
                continue

            if argsobj.gene_finding_mode == "map":
                logv("Filtering Using Hmmsearch Scores.")
                if not hmmfilter.main(this_args, from_folder):
                    print()
                    print(argsobj.formathelp())
                    return
                from_folder = "hmmfilter"
                continue

            elif is_genome:
                logv("Detecting and Resolving Ambiguous Regions.")
                resolve_passed = genome_resolve.main(this_args, from_folder)
                if not resolve_passed:
                    print()
                    print(argsobj.formathelp())
                    return
                from_folder = "resolve"

                logv("Recovering Missing Exons (ExonFinder).")
                if not exonfinder.main(this_args, from_folder):
                    print()
                    print(argsobj.formathelp())
                    return
                from_folder = "exonfinder"

                if argsobj.gene_finding_mode not in {"exonfinder", "multi"}:
                    logv("Filtering Clusters.")
                    if not cluster_consensus.main(this_args, from_folder):
                        print()
                        print(argsobj.formathelp())
                        return
                    from_folder = "clusters"
            else:
                logv("Detecting and Resolving Ambiguous Regions.")
                resolve_passed = reads_resolve.main(this_args, from_folder)
                if not resolve_passed:
                    print()
                    print(argsobj.formathelp())
                from_folder = "resolve"

                logv("Removing Gross Consensus Disagreements.")
                if not internal.main(this_args, from_folder):
                    print()
                    print(argsobj.formathelp())
                from_folder = "internal"

                logv("Recovering lost reads.")
                if not recover.main(this_args, from_folder):
                    print()
                    print(argsobj.formathelp())
                from_folder = "recovered"

    log_step(None, "overall.", elapsed=True)

    return True


if __name__ == "__main__":
    MSG = "Cannot be called directly, please use the module:\nsapphyre OutlierCheck"
    raise RuntimeError(
        MSG,
    )
