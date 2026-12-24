import argparse
import os
from shutil import rmtree

from . import (
    exonfill_stage,
    blosum,
    cluster_consensus,
    genome_resolve,
    scaffold_recheck,
    internal,
    reads_resolve,
    recover,
)
from ..utils.common import is_genome_by_flag, run_root, expand_input_taxa, set_taxa_log
from ..utils.checkpoint import ensure_available, is_sealed, seal
from ..utils.core import log_step, logv, logerr

_PRE_INPUT_FOLDERS = {"trimmed", "align", "coverage/pass"}
_ARCHIVABLE_FOLDERS = {
    "trimmed", "align", "blosum", "resolve",
    "exonfill", "clusters",
}


def runs_blosum(args):
    """True when the outlier stage runs blosum for these arguments."""
    return args.force_blosum or (
        not args.skip_blosum and args.gene_finding_mode not in {"exonfinder", "multi"}
    )


def warn_recover_without_blosum(args):
    """Warn once that --enable-recover does nothing when blosum does not run."""
    if getattr(args, "enable_recover", False) and not runs_blosum(args):
        logv("WARNING: --enable-recover has no effect when blosum does not run "
             "(recover re-admits blosum-kicked reads); ignoring it.", level=0)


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

        orthoset_root = run_root(folder, argsobj.orthoset)
        archive_enabled = argsobj.archive_checkpoints

        def _folder_path(name):
            if name in _PRE_INPUT_FOLDERS:
                return os.path.join(orthoset_root, *name.split("/"))
            return os.path.join(orthoset_root, "outlier", name)

        if argsobj.solo:
            script_name = argsobj.solo.lower()
            logv(f"Processing: {folder}\nRunning {argsobj.solo} in isolation.")
            default_path = {
                "blosum": (
                    (
                        "align"
                        if argsobj.gene_finding_mode in {"multi", "exonfinder"}
                        else "trimmed"
                    ),
                    blosum.main,
                ),
                "resolve": (
                    "blosum",
                    genome_resolve.main,
                ),
                "exonfill": ("resolve", exonfill_stage.main),
                "clusters": ("exonfill", cluster_consensus.main),
                "assembly": ("blosum", reads_resolve.main),
                "internal": ("resolve", internal.main),
                "recover": ("internal", recover.main),
            }
            from_folder, script = default_path[script_name]

            # blosum rewrites outlier/blosum from scratch, as a full run does; clear before the
            # sealed scan so old archives are dropped, not unpacked and resealed
            if script_name == "blosum":
                rmtree(_folder_path("blosum"), ignore_errors=True)

            # A full run seals what it consumed; a lone stage reads several
            # of those folders, so open them all and put them back after.
            sealed = [
                name for name in sorted(_ARCHIVABLE_FOLDERS)
                if is_sealed(_folder_path(name))
            ]
            for name in sealed:
                ensure_available(_folder_path(name))

            if script_name == "blosum":
                script(this_args, is_genome, from_folder)
            else:
                script(this_args, from_folder)

            for name in sealed:
                seal(_folder_path(name), True)

        else:
            logv(f"Processing: {folder}")
            rmtree(os.path.join(orthoset_root, "outlier"), ignore_errors=True)

            consumed_folders = []

            def _mark_consumed(name):
                if name in _ARCHIVABLE_FOLDERS and name not in consumed_folders:
                    consumed_folders.append(name)

            def _seal_consumed_folders():
                for name in consumed_folders:
                    seal(_folder_path(name), archive_enabled)

            def _abort():
                _mark_consumed(input_folder)
                _seal_consumed_folders()
                print()
                print(argsobj.formathelp())

            if argsobj.gene_finding_mode == "exonfinder":
                from_folder = "coverage/pass"
                if not os.path.exists(os.path.join(orthoset_root, from_folder)):
                    from_folder = "align"
            elif argsobj.gene_finding_mode == "multi":
                from_folder = "align"
            else:
                from_folder = "trimmed"

            input_folder = from_folder
            ensure_available(_folder_path(from_folder))
            if not os.path.exists(os.path.join(orthoset_root, from_folder)):
                logerr(f"Input folder not found at {os.path.join(orthoset_root, from_folder)}. Please make sure the previous stage (Align/Flexcull) has run for this taxa.")
                return False

            if runs_blosum(argsobj):
                logv("Blosum62 Outlier Removal.")
                blosum_passed = blosum.main(this_args, is_genome, from_folder)
                if not blosum_passed:
                    _abort()
                    return
                _mark_consumed(from_folder)
                from_folder = "blosum"

            if is_genome:
                logv("Detecting and Resolving Ambiguous Regions.")
                resolve_input = from_folder
                resolve_passed = genome_resolve.main(this_args, from_folder)
                if not resolve_passed:
                    _abort()
                    return
                _mark_consumed(from_folder)
                from_folder = "resolve"

                logv("Recovering Missing Exons (exonfill).")
                if not exonfill_stage.main(this_args, from_folder):
                    _abort()
                    return
                approved, _why = scaffold_recheck.approve(folder, this_args)
                logv("Scaffold recheck: " + (", ".join(f"{v} {k}" for k, v in _why.most_common()) or "nothing deferred"))
                if approved:
                    # the approved joins change the rows, so both stages are run again from resolve's own input
                    for name in ("resolve", "exonfill"):
                        rmtree(_folder_path(name), ignore_errors=True)
                    if not genome_resolve.main(this_args, resolve_input, approved) or not exonfill_stage.main(this_args, from_folder):
                        _abort()
                        return
                _mark_consumed(from_folder)
                from_folder = "exonfill"

                if argsobj.gene_finding_mode not in {"exonfinder", "multi"}:
                    logv("Filtering Clusters.")
                    if not cluster_consensus.main(this_args, from_folder):
                        _abort()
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
                    _abort()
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
