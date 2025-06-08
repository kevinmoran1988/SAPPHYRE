import argparse
import os
from shutil import rmtree
from wrap_rocks import RocksDB
from sapphyre import recover
from . import blosum, splice, hmmfilter, internal, cluster_consensus, read_assembly
from .utils.timekeeper import KeeperMode, TimeKeeper
from .utils import printv


def get_genome(folder):
    rocks_db_path = os.path.join(folder, "rocksdb", "sequences", "nt")
    rocksdb_db = RocksDB(str(rocks_db_path))
    is_genome = rocksdb_db.get("get:isgenome")
    is_genome = is_genome == "True"
    del rocksdb_db
    return is_genome

def main(argsobj):
    timer = TimeKeeper(KeeperMode.DIRECT)
    debug = 0 if argsobj.debug is None else argsobj.debug
    if debug > 1:
        printv("Debug Mode Enabled, Skipping final Excise.", argsobj.verbose, 0)
    for folder in argsobj.INPUT:
        if not os.path.exists(folder):
            printv(
                "ERROR: All folders passed as argument must exists.", argsobj.verbose, 0
            )
            return
        
        this_args = vars(argsobj)
        this_args["INPUT"] = folder
        this_args = argparse.Namespace(**this_args)
        
        is_genome = get_genome(folder)
        
        if argsobj.gene_finding_mode == "prokka":
            return True
        
        if argsobj.solo:
            script_name = argsobj.solo.lower()
            printv(f"Processing: {folder}\nRunning {argsobj.solo} in isolation.", argsobj.verbose)
            default_path = {
                "blosum": ("align" if argsobj.gene_finding_mode in {"map", "multi", "exonfinder"} else "trimmed", blosum.main),
                "hmmfilter": ("blosum", hmmfilter.main),
                "clusters": ("blosum", cluster_consensus.main),
                "splice": ("blosum" if argsobj.gene_finding_mode == "multi" else "clusters", splice.main),
                "assembly": ("blosum", read_assembly.main),
                "internal": ("excise", internal.main),
                "recover": ("internal", recover.main),
            }
            from_folder, script = default_path[script_name]
            
            if script_name == "blosum":
                script(this_args, is_genome, from_folder)
            else:
                script(this_args, from_folder)
            
        else:
            printv(f"Processing: {folder}", argsobj.verbose)
            rmtree(os.path.join(folder, "outlier"), ignore_errors=True)
            if argsobj.gene_finding_mode in {"exonfinder", "map"}:
                from_folder = "coverage/pass"
                if not os.path.exists(os.path.join(folder, from_folder)):
                    from_folder = "align"
            elif argsobj.gene_finding_mode in {"map", "multi"}:
                from_folder = "align"
            else:
                from_folder = "trimmed"

            if not argsobj.skip_blosum and not argsobj.gene_finding_mode in {"exonfinder", "multi"}: # TODO Check exonfinder logic in here now that we exit early
                printv("Blosum62 Outlier Removal.", argsobj.verbose)
                blosum_passed = blosum.main(this_args, is_genome, from_folder)
                if not blosum_passed:
                    print()
                    print(argsobj.formathelp())
                    return
                from_folder = "blosum"
            
            if argsobj.gene_finding_mode in {"mapreads", "mapmulti"}:
                continue

            if argsobj.gene_finding_mode == "map":
                printv("Filtering Using Hmmsearch Scores.", argsobj.verbose)
                if not hmmfilter.main(this_args, from_folder):
                    print()
                    print(argsobj.formathelp())
                    return
                from_folder = "hmmfilter"    
                continue

            elif is_genome:
                if not argsobj.gene_finding_mode in {"exonfinder", "multi"}:
                    printv("Filtering Clusters.", argsobj.verbose)
                    if not cluster_consensus.main(this_args, from_folder):
                        print()
                        print(argsobj.formathelp())
                        return
                    from_folder = "clusters"
                
                printv("Detecting and Splicing Ambiguous Regions.", argsobj.verbose)
                excise_passed = splice.main(this_args, from_folder)
                if not excise_passed:
                    print()
                    print(argsobj.formathelp())
                from_folder = "excise"
            else:   
                printv("Detecting and Removing Ambiguous Regions.", argsobj.verbose)
                excise_passed = read_assembly.main(this_args, from_folder)
                if not excise_passed:
                    print()
                    print(argsobj.formathelp())
                from_folder = "excise"
            
                printv("Removing Gross Consensus Disagreements.", argsobj.verbose)
                if not internal.main(this_args, from_folder):
                    print()
                    print(argsobj.format)
                from_folder = "internal"

                printv("Recovering lost reads.", argsobj.verbose)
                if not recover.main(this_args, from_folder):
                    print()
                    print(argsobj.format)
                from_folder = "recovered"

    printv(f"Took {timer.differential():.2f} seconds overall.", argsobj.verbose)

    return True


if __name__ == "__main__":
    MSG = "Cannot be called directly, please use the module:\nsapphyre OutlierCheck"
    raise RuntimeError(
        MSG,
    )
