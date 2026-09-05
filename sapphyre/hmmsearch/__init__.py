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
        from . import global_windows

        return global_windows.main(args)
    elif mode == "normal":
        from . import windows

        return windows.main(args)
    else:
        from . import exhaustive

        return exhaustive.main(args)
