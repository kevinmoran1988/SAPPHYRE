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
    """Remove a cached RocksDB pointer by key.

    Args:
    ----
        key (Any): Value for key.
    Returns:
    -------
        None: None.
    """
    global rockdb_pointers
    if rockdb_pointers.get(key):
        rockdb_pointers.pop(key)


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
