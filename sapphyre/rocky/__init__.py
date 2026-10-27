from wrap_rocks import wrap_rocks


def create_pointer(key, path, read_only=False):
    """Create pointer.

    Args:
    ----
        key (Any): Value for key.
        path (Any): Filesystem path.
        read_only (Any): Value for read only.
    Returns:
    -------
        None: None.
    """
    global rockdb_pointers
    if not rockdb_pointers.get(key):
        rockdb_pointers[key] = wrap_rocks.RocksDB(path, read_only=read_only)


def close_pointer(key):
    """Close the underlying RocksDB handle and drop the cached pointer.

    Releases the DB (and its lock) via ``RocksDB.close()`` before removing
    the reference, rather than relying on garbage collection to free it.
    """
    global rockdb_pointers
    db = rockdb_pointers.pop(key, None)
    if db is not None:
        db.close()


def close_all_pointers():
    """Close every open RocksDB pointer and clear the registry.

    Use after a crash so no global handle (and its lock) leaks into the next
    taxa, where ``create_pointer`` would otherwise silently reuse it.
    """
    global rockdb_pointers
    for key in list(rockdb_pointers):
        # Called from crash handlers: a failed flush must not escape them.
        try:
            close_pointer(key)
        except OSError as e:
            from ..utils.core import logerr
            logerr(f"Error: closing RocksDB pointer {key}: {e}")


def get_rock(key):
    """Return rock.

    Args:
    ----
        key (Any): Value for key.
    Returns:
    -------
        Any: Computed result for get rock.
    """
    global rockdb_pointers
    return rockdb_pointers[key]


def get_pointer(key):
    """Return pointer.

    Args:
    ----
        key (Any): Value for key.
    Returns:
    -------
        Any: Computed result for get pointer.
    """
    global rockdb_pointers
    return key in rockdb_pointers


rockdb_pointers = {}
