"""Dispatcher for genomic hmmsearch modes."""


def main(args):
    mode = args.mode
    
    if mode == "global_windows":
        from . import global_windows
        return global_windows.main(args)
    elif mode == "normal":
        from . import windows
        return windows.main(args)
    else:
        from . import exhaustive
        return exhaustive.main(args)