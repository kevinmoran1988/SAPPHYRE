import argparse
import os

MODE_STAMP = "hmmsearch.mode"


def _mode_changed(root, mode):
    """True when the cached BATH tables were searched in another mode; no stamp counts as this mode."""
    stamp = os.path.join(root, MODE_STAMP)
    if not os.path.exists(stamp):
        return False
    with open(stamp) as f:
        return f.read().strip() != mode


def _write_mode_stamp(root, mode):
    """Record the mode the hmmsearch/ tables are searched in."""
    os.makedirs(root, exist_ok=True)
    with open(os.path.join(root, MODE_STAMP), "w") as f:
        f.write(mode)


def main(args):
    """Run the   init   entry point.

    Args:
    ----
        args (Any): Parsed command-line arguments.
    Returns:
    -------
        Any: Status/result produced by the main workflow.
    """
    mode = args.mode
    gene_finding_mode = args.gene_finding_mode

    if gene_finding_mode == "multi" and mode != "exhaustive":
        mode = "global_windows"

    if getattr(args, "map_full_seq", False) and mode in ("exhaustive", "global_windows"):
        from ..utils.core import logerr
        logerr(f"-mfs/--map-full-seq is not supported by hmmsearch --mode {mode}"
               f"{' (chosen by -gfm multi)' if gene_finding_mode == 'multi' and args.mode != 'exhaustive' else ''}; "
               "use --mode normal or drop -mfs.")
        return False

    if mode == "global_windows":
        from . import global_windows as searcher
    elif mode == "normal":
        from . import windows as searcher
    else:
        from . import exhaustive as searcher

    from ..utils.checkpoint import seal_flat_folders
    from ..utils.common import run_root

    if not args.overwrite and _mode_changed(run_root(args.INPUT, args.orthoset), mode):
        from ..utils.core import logv
        logv(f"hmmsearch mode changed to {mode}; searching every gene again", level=0)
        args = argparse.Namespace(**{**vars(args), "overwrite": True})
    _write_mode_stamp(run_root(args.INPUT, args.orthoset), mode)
    result = searcher.main(args)
    seal_flat_folders(run_root(args.INPUT, args.orthoset))
    return result
