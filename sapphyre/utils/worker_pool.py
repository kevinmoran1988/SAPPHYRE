"""Process-wide worker pool, forked once while the process is still small.

``fork()`` copies the parent's page tables, so the cost scales with how much
memory the parent holds: a 32-worker pool costs ~0.06s from a fresh process
and ~8s once the parent reaches 3.5 GB.  A pool forked per taxa therefore gets
steadily more expensive through an ``auto`` run, where one process handles
every taxa in turn (measured: 10.87s on the "Grabbing necessary directories"
step, against 0.3s of actual work).  One pool, forked on first use and reused,
pays that once -- and its workers inherit a small parent rather than a fat one.
"""

import os
from multiprocessing import get_context

_pool = None
_pool_pid = None


def get_shared_pool(workers):
    """Return the process-wide fork pool, creating it on first use.

    Returns None for ``workers <= 1`` (callers run their work inline).  The
    pool keeps the size the first caller asked for; a later caller wanting
    more just queues behind the workers there are.  A pool inherited by a
    forked child is not the child's to use, so the child gets None.
    """
    global _pool, _pool_pid
    if workers <= 1:
        return None
    if _pool is not None:
        if _pool_pid == os.getpid():
            return _pool
        _pool = None  # inherited across a fork
        _pool_pid = None
        return None
    # fork, not 3.14's forkserver default: forkserver workers re-import
    # sapphyre and its dependencies.
    _pool = get_context("fork").Pool(workers)
    _pool_pid = os.getpid()
    return _pool


def close_shared_pool():
    """Close the shared pool if this process owns one. Called once, at exit."""
    global _pool, _pool_pid
    if _pool is not None and _pool_pid == os.getpid():
        _pool.close()
        _pool.join()
    _pool = None
    _pool_pid = None
