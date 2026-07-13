"""Store-only tar checkpointing for pipeline intermediate folders.

Each pipeline stage writes its per-gene output into ``aa``/``nt`` subfolders
(potentially thousands of small, already-gzipped files) which creates heavy
inode/file-count pressure. Once a stage's output has been fully consumed by the
next stage, each of those subfolders is packed **in place** into a store-only
sibling tar *inside* the stage folder -- ``<folder>/aa.tar`` and
``<folder>/nt.tar`` -- and the loose ``aa``/``nt`` subfolders are removed. The
subfolders are extracted back on demand before a consumer reads them (e.g. on a
``--start`` resume). Store-only means no second compression pass: the files are
already gzipped, so recompressing buys nothing.

Only the per-gene ``aa``/``nt`` subfolders are packed; the tars live inside the
stage folder alongside its aggregate files (coords GFFs, cluster CSVs, logs),
which are never read, moved, or deleted. Keeping the tars in-folder avoids
scattering ``<folder>.tar`` siblings next to every stage directory.

Sealing is triggered by the *consumer* stage on completion ("tar the previous
stage once the subsequent stage finishes"), so in a fresh linear run a folder is
loose the whole time its consumer reads it and is sealed exactly once.

Archiving shells out to the system ``tar`` binary rather than the stdlib
``tarfile`` module. The container holds thousands of tiny members, so the cost is
dominated by per-file framing and byte copying -- work GNU tar does entirely in C,
while ``tarfile`` does it per-member in the interpreter. ``tar`` is present on
every Linux host and needs no install, unlike a linked native library.
"""
import os
import subprocess
from shutil import rmtree

# The per-gene subfolders that carry the inode pressure. Aggregate files that
# live beside them in the stage folder are deliberately left loose.
CHECKPOINT_SUBDIRS = ("aa", "nt")


def _fsync_path(path):
    """Flush a freshly written archive to disk before it is renamed into place.

    Opened O_RDWR (not O_RDONLY): Linux fsyncs a read-only fd fine, but Windows
    ``os.fsync`` needs a writable handle -- O_RDWR works on both.
    """
    fd = os.open(path, os.O_RDWR)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


def _tp(path):
    """Absolute path with forward slashes for handing to ``tar``.

    A no-op on Linux (``os.sep`` is already ``/``); on msys/Windows it converts
    backslashes, which GNU tar otherwise mis-parses in ``-f``/``-C`` arguments.
    """
    return os.path.abspath(path).replace(os.sep, "/")


def _run_tar(args):
    """Run ``tar`` with ``args``, raising with its stderr on a non-zero exit.

    ``--force-local`` keeps GNU tar from reading a colon in the archive path as a
    remote ``host:file`` spec (harmless on Linux paths; matters only where a path
    can carry a drive-letter colon).
    """
    proc = subprocess.run(
        ["tar", "--force-local", *args],
        stdout=subprocess.DEVNULL,
        stderr=subprocess.PIPE,
    )
    if proc.returncode != 0:
        raise RuntimeError(
            f"tar {' '.join(args)} failed (exit {proc.returncode}): "
            f"{proc.stderr.decode(errors='replace').strip()}"
        )


def _write_archive(tmp_path, folder, members):
    """Write a store-only tar at ``tmp_path`` holding ``members`` of ``folder``.

    ``-C folder`` makes tar resolve the members relative to ``folder``, so their
    archive names are relative and extraction back into ``folder`` restores the
    original layout. No ``z``/``j`` filter -> store-only, no compression. The
    output path is made absolute so ``-C``'s chdir cannot affect where it lands.
    """
    tmp_path = os.path.abspath(tmp_path)
    _run_tar(["-cf", _tp(tmp_path), "-C", _tp(folder), *members])
    _fsync_path(tmp_path)


def _write_archive_all(tmp_path, folder):
    """Write a store-only tar of everything in ``folder`` bar the checkpoint tar.

    For flat folders (hmmsearch) whose thousands of members would overflow argv:
    archive ``.`` and let tar walk the tree in C. ``tmp_path`` must live OUTSIDE
    ``folder`` so tar never tries to archive the file it is currently writing.
    """
    tmp_path = os.path.abspath(tmp_path)
    _run_tar([
        "-cf", _tp(tmp_path),
        "-C", _tp(folder),
        f"--exclude=./{_FLAT_TAR_NAME}",
        ".",
    ])
    _fsync_path(tmp_path)


def _extract_archive(tar_path, folder):
    """Extract a store-only tar into ``folder``."""
    _run_tar(["-xf", _tp(tar_path), "-C", _tp(folder)])


def _subtar_path(folder, sub):
    """Return the in-folder ``<folder>/<sub>.tar`` path for a per-gene subdir."""
    return os.path.join(str(folder), sub + ".tar")


def is_sealed(folder):
    """True when at least one per-gene subdir has been packed into an in-folder tar.

    Args:
    ----
        folder (Any): Path to a stage output folder.
    Returns:
    -------
        bool: True if a checkpoint tar exists and its loose subfolder is absent
            (i.e. the folder needs extracting before use).
    """
    folder = str(folder)
    return any(
        os.path.isfile(_subtar_path(folder, sub))
        and not os.path.isdir(os.path.join(folder, sub))
        for sub in CHECKPOINT_SUBDIRS
    )


def seal(folder, enabled=False):
    """Pack ``folder``'s aa/nt subfolders into store-only in-folder tars.

    Each present ``aa``/``nt`` subfolder becomes ``<folder>/<sub>.tar`` and the
    loose subfolder is removed; every other file in ``folder`` is left untouched.
    Writing goes to a temp file that is fsync'd and atomically renamed, so a
    crash mid-seal never leaves a partial tar masquerading as a checkpoint.

    Args:
    ----
        folder (Any): Path to the stage output folder to seal.
        enabled (Any): When falsy, this is a no-op. Archiving is off by default;
            pass ``--archive-checkpoints`` to opt in. Extraction via
            :func:`ensure_available` is not gated by this.
    Returns:
    -------
        None: None.
    """
    if not enabled:
        return
    folder = str(folder)
    for sub in CHECKPOINT_SUBDIRS:
        subpath = os.path.join(folder, sub)
        if not os.path.isdir(subpath):
            continue

        tar_path = _subtar_path(folder, sub)
        tmp_path = tar_path + ".tmp"
        if os.path.exists(tmp_path):
            os.remove(tmp_path)

        _write_archive(tmp_path, folder, [sub])
        os.replace(tmp_path, tar_path)

        rmtree(subpath)


def ensure_available(folder):
    """Extract a sealed ``folder``'s aa/nt tars back to loose subfolders if needed.

    Always active (independent of whether sealing was enabled via
    ``--archive-checkpoints``) so folders sealed by an earlier run stay readable.
    No-op for a subdir that has
    no tar or whose loose folder is already present. The tars are left in place;
    the consumer stage overwrites them when it re-seals, or clears them via
    :func:`clear_seal` when it regenerates.

    Args:
    ----
        folder (Any): Path to the stage output folder to make available.
    Returns:
    -------
        None: None.
    """
    folder = str(folder)
    for sub in CHECKPOINT_SUBDIRS:
        tar_path = _subtar_path(folder, sub)
        if not os.path.isfile(tar_path):
            continue
        if os.path.isdir(os.path.join(folder, sub)):
            continue
        _extract_archive(tar_path, folder)


def clear_seal(folder):
    """Remove stale in-folder aa/nt tars left by a previous run.

    Used at the entry of stages that unconditionally regenerate their output, so
    a fresh loose folder never coexists with an orphaned checkpoint tar.

    Args:
    ----
        folder (Any): Path to the stage output folder whose tars should be dropped.
    Returns:
    -------
        None: None.
    """
    folder = str(folder)
    for sub in CHECKPOINT_SUBDIRS:
        tar_path = _subtar_path(folder, sub)
        if os.path.isfile(tar_path):
            os.remove(tar_path)


# ---------------------------------------------------------------------------
# Flat-folder variant: for stages like hmmsearch whose per-gene files live
# directly in the folder (``<gene>.bathtbl`` / ``<gene>.bathout``) rather than
# under aa/nt subdirs. The whole folder's contents collapse into one in-folder
# ``.checkpoint.tar``; the folder itself is kept so the tar has a home.
# ---------------------------------------------------------------------------

_FLAT_TAR_NAME = ".checkpoint.tar"


def _flat_tar_path(folder):
    return os.path.join(str(folder), _FLAT_TAR_NAME)


def is_flat_sealed(folder):
    """True when a flat folder's contents have been packed into its checkpoint tar.

    Args:
    ----
        folder (Any): Path to a flat stage output folder.
    Returns:
    -------
        bool: True if the checkpoint tar is the only remaining entry.
    """
    folder = str(folder)
    if not os.path.isfile(_flat_tar_path(folder)):
        return False
    return all(entry == _FLAT_TAR_NAME for entry in os.listdir(folder))


def seal_flat(folder, enabled=False):
    """Pack every entry in a flat folder into a store-only in-folder tar.

    All entries except the checkpoint tar are added to ``<folder>/.checkpoint.tar``
    (store-only; the files are already gzipped) and then removed. Atomic
    tmp+fsync+rename, same as :func:`seal`.

    Args:
    ----
        folder (Any): Path to the flat stage output folder to seal.
        enabled (Any): When falsy, this is a no-op (the opt-out flag).
    Returns:
    -------
        None: None.
    """
    if not enabled:
        return
    folder = str(folder)
    if not os.path.isdir(folder):
        return

    tar_path = _flat_tar_path(folder)
    # The temp archive lives OUTSIDE the folder (in its parent): seal_flat tars
    # the folder's whole contents ("."), so a temp inside it would archive
    # itself. Same filesystem as the folder, so the final os.replace is atomic.
    tmp_path = os.path.join(
        os.path.dirname(os.path.abspath(folder)),
        os.path.basename(os.path.normpath(folder)) + ".checkpoint.tar.tmp",
    )
    if os.path.exists(tmp_path):
        os.remove(tmp_path)

    entries = [e for e in os.listdir(folder) if e != _FLAT_TAR_NAME]
    if not entries:
        return

    _write_archive_all(tmp_path, folder)
    os.replace(tmp_path, tar_path)

    for entry in entries:
        entry_path = os.path.join(folder, entry)
        if os.path.isdir(entry_path):
            rmtree(entry_path)
        else:
            os.remove(entry_path)


def ensure_flat_available(folder):
    """Extract a sealed flat folder's checkpoint tar back to loose entries if needed.

    Always active (independent of the opt-out flag). No-op if there is no
    checkpoint tar or the folder already holds loose entries. The tar is left in
    place; a later re-seal overwrites it, or :func:`clear_flat_seal` drops it.

    Args:
    ----
        folder (Any): Path to the flat stage output folder to make available.
    Returns:
    -------
        None: None.
    """
    folder = str(folder)
    if not is_flat_sealed(folder):
        return
    _extract_archive(_flat_tar_path(folder), folder)


def clear_flat_seal(folder):
    """Remove a stale flat-folder ``.checkpoint.tar`` left by a previous run."""
    tar_path = _flat_tar_path(folder)
    if os.path.isfile(tar_path):
        os.remove(tar_path)
