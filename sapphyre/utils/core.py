from os import path


def iter_queue(queue):
    """Yield items from a queue until it is empty.

    Args:
    ----
        queue (Any): Multiprocessing queue used to send results.
    Returns:
    -------
        Generator: Generator of processed results.
    """
    while not queue.empty():
        result = queue.get()
        yield result


def printv(msg, verbosity, reqverb=1) -> None:
    """Print a message when the verbosity threshold is met.

    Args:
    ----
        msg (Any): Value for msg.
        verbosity (Any): Verbosity level.
        reqverb (Any): Value for reqverb.
    Returns:
    -------
        None: None.
    """
    if verbosity >= reqverb:
        print(msg)
    # Future logging functionality can be added here


def get_temp_dir():
    """Return temp dir.

    Args:
    ----
        None
    Returns:
    -------
        Any: Computed result for get temp dir.
    """
    if path.exists("/dev/shm"):
        return "/dev/shm"
    if path.exists("/run/shm"):
        return "/run/shm"
    return None
