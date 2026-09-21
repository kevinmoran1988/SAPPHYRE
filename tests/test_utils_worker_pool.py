"""Hand-written tests for the process-wide worker pool."""

import os

import pytest

from sapphyre.utils import worker_pool
from sapphyre.utils.worker_pool import close_shared_pool, get_shared_pool

# pytest runs multi-threaded; forking a pool there is fine but warns.
pytestmark = pytest.mark.filterwarnings("ignore::DeprecationWarning")


def teardown_function():
    close_shared_pool()


def test_single_worker_gets_no_pool():
    assert get_shared_pool(1) is None
    assert get_shared_pool(0) is None


def test_pool_is_forked_once_and_reused():
    first = get_shared_pool(2)
    assert first is not None
    assert get_shared_pool(2) is first
    assert get_shared_pool(8) is first  # a later, larger ask queues instead
    assert first.map(abs, [-1, -2]) == [1, 2]


def test_close_lets_the_next_call_fork_again():
    first = get_shared_pool(2)
    close_shared_pool()
    assert worker_pool._pool is None
    second = get_shared_pool(2)
    assert second is not first


def test_forked_child_does_not_reuse_the_parents_pool():
    """A worker that inherited the handle across a fork runs its work inline."""
    get_shared_pool(2)
    worker_pool._pool_pid = os.getpid() + 1  # as if inherited by a child
    assert get_shared_pool(2) is None


def test_close_without_a_pool_is_a_noop():
    close_shared_pool()
    close_shared_pool()
    assert worker_pool._pool is None
