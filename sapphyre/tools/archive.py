import os
import tarfile
import traceback
from multiprocessing.pool import Pool
from shutil import rmtree

from ..utils.timekeeper import KeeperMode, TimeKeeper
from ..utils.core import printv


def archive_worker(folder_to_archive, verbosity, keep_original) -> None:
    """Archive worker.

    Args:
    ----
        folder_to_archive (Any): Value for folder to archive.
        verbosity (Any): Verbosity level.
        keep_original (Any): Boolean flag controlling whether to original.
    Returns:
    -------
        None: None.
    """
    if os.path.isdir(folder_to_archive) or os.path.isfile(folder_to_archive):
        printv(f"Archiving {folder_to_archive}", verbosity, 1)
        tar_path = str(folder_to_archive) + ".tar.gz"
        try:
            with tarfile.open(tar_path, "w:gz") as tf:
                tf.add(
                    str(folder_to_archive), arcname=os.path.split(folder_to_archive)[-1]
                )
        except Exception:
            printv(f"Failed to archive {folder_to_archive}, retrying", verbosity, 0)
            traceback.print_exc()
            if os.path.exists(tar_path):
                os.remove(tar_path)
            with tarfile.open(tar_path, "w:gz") as tf:
                tf.add(
                    str(folder_to_archive), arcname=os.path.split(folder_to_archive)[-1]
                )

        if not keep_original:
            if os.path.isdir(folder_to_archive):
                rmtree(folder_to_archive)
            else:
                os.remove(folder_to_archive)


def unarchive_worker(file_to_unarchive, verbosity, keep_original) -> None:
    """Extract one archive file and optionally delete the archive.

    Args:
    ----
        file_to_unarchive (Any): Value for file to unarchive.
        verbosity (Any): Verbosity level.
        keep_original (Any): Boolean flag controlling whether to original.
    Returns:
    -------
        None: None.
    """
    if os.path.exists(file_to_unarchive):
        printv(f"Unarchiving {file_to_unarchive}", verbosity, 1)
        with tarfile.open(file_to_unarchive) as tf:
            tf.extractall(os.path.split(file_to_unarchive)[0])

        if not keep_original:
            os.remove(file_to_unarchive)


def process_folder(args, superfolder_path):
    """Process folder.

    Args:
    ----
        args (Any): Parsed command-line arguments.
        superfolder_path (Any): Path to superfolder.
    Returns:
    -------
        Any: Computed result for process folder.
    """
    if not args.specific_directories:
        sub_folders = {
            "blosum",
            "hmmfilter",
            "clusters",
            "excise",
            "resolve",
            "internal",
            "recovered",
            "trimmed",
            "motif",
            "miniprot",
        }
        directories_to_archive = {
            "align",
            "nt_aligned",
            "outlier",
            "trimmed",
            "aa_merged",
            "nt_merged",
            "merge",
            "hmmsearch",
            "rocksdb",
            "motif",
            "miniprot",
            "exonerate",
            "coords",
            "aa",
            "nt",
            "top",
            "very.csv",
            "fast.csv",
            "sensitive.csv",
            "mid.csv",
            "more.csv",
            "ultra.csv",
            # Backward compatibility with legacy runs.
            "very.tsv",
            "fast.tsv",
            "sensitive.tsv",
            "mid.tsv",
            "more.tsv",
            "ultra.tsv",
        }
    else:
        directories_to_archive = args.specific_directories

    if args.unarchive:
        directories_to_archive = [i + ".tar.gz" for i in directories_to_archive] + [
            "diamond.tar.gz"
        ]  # Add diamond

    arguments = []
    for root, _, files in os.walk(superfolder_path):
        #  unarchive logic
        if args.unarchive:
            for file in files:
                if file in directories_to_archive:
                    arguments.append(
                        (
                            os.path.join(root, file),
                            args.verbose,
                            args.keep_original,
                        ),
                    )
        #  archive logic
        elif os.path.basename(root) in directories_to_archive:
            if os.path.basename(os.path.split(root)[0]) in sub_folders:
                continue
            if (
                os.path.basename(os.path.split(root)[0]) == "sequences"
            ):  # rocksdb/sequences
                continue

            arguments.append(
                (
                    root,
                    args.verbose,
                    args.keep_original,
                ),
            )
        else:
            for file in files:
                if file in directories_to_archive:
                    arguments.append(
                        (
                            os.path.join(root, file),
                            args.verbose,
                            args.keep_original,
                        ),
                    )
    return arguments


def main(args):
    """Run the archive entry point.

    Args:
    ----
        args (Any): Parsed command-line arguments.
    Returns:
    -------
        bool: True when the operation succeeds or condition is met; otherwise False.
    """
    global_time = TimeKeeper(KeeperMode.DIRECT)
    if not all(os.path.exists(i) for i in args.INPUT):
        printv("ERROR: All folders passed as argument must exists.", args.verbose, 0)
        return False

    arguments = []
    for input_path in args.INPUT:
        arguments.extend(process_folder(args, input_path))
    command = unarchive_worker if args.unarchive else archive_worker
    if args.unarchive:
        printv(f"Found {len(arguments)} directories to unarchive", args.verbose, 0)
    else:
        printv(f"Found {len(arguments)} directories to archive", args.verbose, 0)
    if args.processes <= 1:
        for arg in arguments:
            command(*arg)
    else:
        with Pool(args.processes) as pool:
            pool.starmap(command, arguments)

    printv(f"Done! Took {global_time.differential():.2f}s overall.", args.verbose, 0)
    return True


if __name__ == "__main__":
    msg = "Cannot be called directly, please use the module:\nsapphyre archiver"
    raise Exception(
        msg,
    )
