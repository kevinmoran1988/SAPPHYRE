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

    result = searcher.main(args)
    seal_flat_folders(run_root(args.INPUT, args.orthoset))
    return result
