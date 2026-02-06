def main(args):
    mode = args.mode
    gene_finding_mode = args.gene_finding_mode
    
    if gene_finding_mode == "multi":
        mode = "exhaustive" # overwrite mode
    
    if mode == "global_windows":
        from . import global_windows
        return global_windows.main(args)
    elif mode == "normal":
        from . import windows
        return windows.main(args)
    else:
        from . import exhaustive
        return exhaustive.main(args)