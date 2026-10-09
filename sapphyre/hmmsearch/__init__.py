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
