import argparse
import os
from shutil import rmtree

from . import (
    exonfill_stage,
    blosum,
    cluster_consensus,
    exonfinder,
    genome_resolve,
    hmmfilter,
    internal,
    reads_resolve,
    recover,
)
from ..utils.common import is_genome_by_flag, run_root, expand_input_taxa, set_taxa_log
from ..utils.checkpoint import ensure_available, seal
from ..utils.core import log_step, logv, logerr

_PRE_INPUT_FOLDERS = {"trimmed", "align", "coverage/pass"}
_ARCHIVABLE_FOLDERS = {
    "trimmed", "align", "blosum", "hmmfilter", "resolve",
    "exonfill", "exonfinder", "clusters",
}


def _fill_folder():
    """outlier folder of the exon recovery step: exonfill, or exonfinder under SAPPHYRE_FILL=exonfinder"""
    return "exonfinder" if os.environ.get("SAPPHYRE_FILL", "exonfill") == "exonfinder" else "exonfill"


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
    for folder in expand_input_taxa(argsobj.INPUT):
        if not os.path.exists(folder):
            logv("ERROR: All folders passed as argument must exists.", level=0)
            return

        set_taxa_log(folder, argsobj)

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
                "exonfill": ("resolve", exonfill_stage.main),
                "clusters": (_fill_folder(), cluster_consensus.main),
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
            rmtree(os.path.join(orthoset_root, "outlier"), ignore_errors=True)

            archive_enabled = argsobj.archive_checkpoints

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
            elif argsobj.gene_finding_mode == "multi":
                from_folder = "align"
            else:
                from_folder = "trimmed"

            ensure_available(_folder_path(from_folder))
            if not os.path.exists(os.path.join(orthoset_root, from_folder)):
                logerr(f"Input folder not found at {os.path.join(orthoset_root, from_folder)}. Please make sure the previous stage (Align/Flexcull) has run for this taxa.")
                return False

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
                _mark_consumed(from_folder)
                from_folder = "blosum"

            if argsobj.gene_finding_mode in {"mapreads", "mapmulti"}:
                _seal_consumed_folders()
                continue

            if argsobj.gene_finding_mode == "map":
                logv("Filtering Using Hmmsearch Scores.")
                if not hmmfilter.main(this_args, from_folder):
                    print()
                    print(argsobj.formathelp())
                    return
                _mark_consumed(from_folder)
                from_folder = "hmmfilter"
                _seal_consumed_folders()
                continue

            elif is_genome:
                logv("Detecting and Resolving Ambiguous Regions.")
                resolve_passed = genome_resolve.main(this_args, from_folder)
                if not resolve_passed:
                    print()
                    print(argsobj.formathelp())
                    return
                _mark_consumed(from_folder)
                from_folder = "resolve"

                # exonfill recovers exons by default; SAPPHYRE_FILL=exonfinder restores exonfinder
                fill_folder = _fill_folder()
                if fill_folder == "exonfill":
                    logv("Recovering Missing Exons (exonfill).")
                    recovered = exonfill_stage.main(this_args, from_folder, replace=True)
                else:
                    logv("Recovering Missing Exons (ExonFinder).")
                    recovered = exonfinder.main(this_args, from_folder)
                if not recovered:
                    print()
                    print(argsobj.formathelp())
                    return
                _mark_consumed(from_folder)
                from_folder = fill_folder

                if argsobj.gene_finding_mode not in {"exonfinder", "multi"}:
                    logv("Filtering Clusters.")
                    if not cluster_consensus.main(this_args, from_folder):
                        print()
                        print(argsobj.formathelp())
                        return
                    _mark_consumed(from_folder)
                    from_folder = "clusters"
            else:
                logv("Detecting and Resolving Ambiguous Regions.")
                # reads_resolve folds internal + recover in memory and writes only
                # the terminal output to outlier/resolve/ -- no separate internal/
                # or recovered/ folders. The modules stay importable (solo mode)
                # and are invoked via reads_resolve's in-memory entry points.
                resolve_passed = reads_resolve.main(this_args, from_folder)
                if not resolve_passed:
                    print()
                    print(argsobj.formathelp())
                    return
                _mark_consumed(from_folder)
                from_folder = "resolve"

            _seal_consumed_folders()

    log_step(None, "overall.", module=True)

    return True


if __name__ == "__main__":
    MSG = "Cannot be called directly, please use the module:\nsapphyre OutlierCheck"
    raise RuntimeError(
        MSG,
    )
