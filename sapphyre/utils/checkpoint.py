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
import io
import os
import subprocess
import tarfile
from shutil import rmtree

from isal import igzip as isal_gzip

# The per-gene subfolders that carry the inode pressure. Aggregate files that
# live beside them in the stage folder are deliberately left loose.
CHECKPOINT_SUBDIRS = ("aa", "nt")

# Scratch names used while a subfolder is being unpacked or deleted.
_STAGING_SUFFIX = ".unpacking"
_DOOMED_SUFFIX = ".removing"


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


def _flush_extracted(path):
    """Make freshly extracted files durable before their tar is removed.

    ``tar -x`` does not fsync, so without this an OS crash or power loss soon
    after unpacking could leave empty files and no tar to restore them from.
    ``os.sync`` flushes everything in one call; where it is missing (Windows)
    each file under ``path`` is fsync'd instead.
    """
    if hasattr(os, "sync"):
        os.sync()
        return
    for root, _, files in os.walk(path):
        for name in files:
            _fsync_path(os.path.join(root, name))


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
    """True when ``folder`` holds an aa or nt checkpoint tar."""
    return any(os.path.isfile(_subtar_path(folder, sub)) for sub in CHECKPOINT_SUBDIRS)


def sealed_members(folder, sub):
    """(tar_path, name, offset, size) of each file in a sealed subfolder, or None when not sealed."""
    tar_path = _subtar_path(folder, sub)
    if not os.path.isfile(tar_path):
        return None
    # Store-only, so each file is one byte range that can be read in place.
    with tarfile.open(tar_path, "r:") as tar:
        return [
            (tar_path, os.path.basename(member.name), member.offset_data, member.size)
            for member in tar
            if member.isfile()
        ]


def seal(folder, enabled=False):
    """Pack ``folder``'s aa/nt subfolders into store-only in-folder tars.

    Each present ``aa``/``nt`` subfolder becomes ``<folder>/<sub>.tar`` and the
    loose subfolder is removed; every other file in ``folder`` is left untouched.
    The tar is written to a temp file, fsync'd and renamed into place, and the
    loose subfolder is renamed aside before it is deleted, so an interrupted
    seal leaves either the whole subfolder or the whole tar, never part of one.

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

        doomed = subpath + _DOOMED_SUFFIX
        rmtree(doomed, ignore_errors=True)
        os.rename(subpath, doomed)
        rmtree(doomed)


def ensure_available(folder):
    """Extract a sealed ``folder``'s aa/nt tars back to loose subfolders if needed.

    Always active (independent of whether sealing was enabled via
    ``--archive-checkpoints``) so folders sealed by an earlier run stay readable.
    A tar is extracted to a staging folder, renamed into place and flushed to
    disk, and only then removed.
    A loose subfolder that is already present is used as it is and its tar is
    left alone.

    Args:
    ----
        folder (Any): Path to the stage output folder to make available.
    Returns:
    -------
        None: None.
    """
    folder = str(folder)
    for sub in CHECKPOINT_SUBDIRS:
        subpath = os.path.join(folder, sub)
        # Left behind when a seal was interrupted after its tar landed.
        rmtree(subpath + _DOOMED_SUFFIX, ignore_errors=True)

        tar_path = _subtar_path(folder, sub)
        if not os.path.isfile(tar_path) or os.path.isdir(subpath):
            continue

        staging = subpath + _STAGING_SUFFIX
        rmtree(staging, ignore_errors=True)
        os.makedirs(staging)
        _extract_archive(tar_path, staging)
        os.rename(os.path.join(staging, sub), subpath)
        os.rmdir(staging)
        _flush_extracted(subpath)
        os.remove(tar_path)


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
# Flat-folder variant: for folders whose per-gene files live directly in the
# folder rather than under aa/nt subdirs -- ``hmmsearch``, ``top`` and the
# ``bhmm`` model cache. The whole folder's contents collapse into one in-folder
# ``.checkpoint.tar``; the folder itself is kept so the tar has a home. Only
# pipeline stages read these folders, so they are always sealed.
# ---------------------------------------------------------------------------

_FLAT_TAR_NAME = ".checkpoint.tar"
FLAT_FOLDERS = ("hmmsearch", "top", "bhmm")


def _flat_tar_path(folder):
    return os.path.join(str(folder), _FLAT_TAR_NAME)


def seal_flat(folder):
    """Pack every entry in a flat folder into a store-only in-folder tar.

    All entries except the checkpoint tar are added to ``<folder>/.checkpoint.tar``
    and then removed. Atomic tmp+fsync+rename, same as :func:`seal`.

    Args:
    ----
        folder (Any): Path to the flat stage output folder to seal.
    Returns:
    -------
        None: None.
    """
    folder = str(folder)
    if not os.path.isdir(folder) or os.listdir(folder) == [_FLAT_TAR_NAME]:
        return

    # A tar left by an interrupted seal holds entries already removed from the
    # folder; restore them so the new tar is built from the whole set.
    ensure_flat_available(folder)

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

    entries = os.listdir(folder)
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


def _refuse_archived(folder):
    """Stop when `sapphyre archive` packed this flat folder away."""
    if not os.path.isdir(folder) and os.path.isfile(folder + ".tar.gz"):
        raise RuntimeError(
            f"{folder} was packed by `sapphyre archive`. "
            "Run `sapphyre archive --unarchive` on this run before rerunning stages."
        )


def flat_members(folder):
    """{name: (tar_path, offset, size)} of a sealed flat folder's files, or None when it is loose."""
    folder = str(folder)
    _refuse_archived(folder)
    tar_path = _flat_tar_path(folder)
    if not os.path.isfile(tar_path):
        return None
    with tarfile.open(tar_path, "r:") as tar:
        return {
            os.path.normpath(member.name): (tar_path, member.offset_data, member.size)
            for member in tar
            if member.isfile()
        }


def read_member(tar_path, offset, size):
    """Bytes of one file stored in a checkpoint tar."""
    with open(tar_path, "rb") as fp:
        fp.seek(offset)
        return fp.read(size)


def seal_flat_folders(run_root):
    """Seal every flat folder under a run root; missing ones are skipped."""
    for name in FLAT_FOLDERS:
        seal_flat(os.path.join(str(run_root), name))


def ensure_flat_available(folder):
    """Extract a flat folder's checkpoint tar back to loose entries and drop the tar.

    The tar is removed once unpacked, so a tar that is present is the whole
    folder: it is extracted over any loose entries an interrupted seal or
    unpack left behind. No-op when there is no tar.

    Args:
    ----
        folder (Any): Path to the flat stage output folder to make available.
    Returns:
    -------
        None: None.
    """
    folder = str(folder)
    _refuse_archived(folder)
    tar_path = _flat_tar_path(folder)
    if not os.path.isfile(tar_path):
        return
    _extract_archive(tar_path, folder)
    _flush_extracted(folder)
    os.remove(tar_path)


# ---------------------------------------------------------------------------
# Exonfill's rows/ and work/ folders are sealed like the flat folders above, but
# by the exonfill stage itself, and their files are read in place afterwards:
# each file is gzipped first (pack_flat), so the tar stays store-only and one
# gene's file is read without unpacking anything (FlatFolder).
# ---------------------------------------------------------------------------


def pack_flat(folder):
    """Gzip every plain file in a flat folder (isal), then seal it into its in-folder tar.

    A file already ending in .gz is kept as it is; subfolders are sealed as they are.
    No-op when the folder is missing.

    Args:
    ----
        folder (Any): Path to the flat folder to pack.
    Returns:
    -------
        None: None.
    """
    folder = str(folder)
    if not os.path.isdir(folder):
        return
    ensure_flat_available(folder)
    for name in os.listdir(folder):
        p = os.path.join(folder, name)
        if name.endswith(".gz") or not os.path.isfile(p):
            continue
        with open(p, "rb") as fp:
            data = fp.read()
        with open(p + ".gz", "wb") as fp:
            fp.write(isal_gzip.compress(data))
        os.remove(p)
    seal_flat(folder)


class FlatFolder:
    """The files of a flat folder, read where they are: loose, or inside its .checkpoint.tar.

    A name is found as stored or with .gz added, and read decompressed either way, so runs
    from before pack_flat (plain or gzipped loose files) and after it read alike. Holds only
    plain data, so a forked or spawned worker can take it from its parent.
    """

    def __init__(self, folder):
        self.folder = str(folder)
        self.members = flat_members(self.folder) if os.path.isdir(self.folder) else None
        if self.members is not None:
            self.names = frozenset(self.members)
        elif os.path.isdir(self.folder):
            self.names = frozenset(n for n in os.listdir(self.folder) if n != _FLAT_TAR_NAME)
        else:
            self.names = frozenset()

    def stored(self, name):
        """The name a file is kept under (name or name.gz), or None when it is absent."""
        for n in (name, name + ".gz"):
            if n in self.names:
                return n
        return None

    def __contains__(self, name):
        return self.stored(name) is not None

    def listdir(self):
        """Every file's name, with any .gz dropped."""
        return sorted({n.removesuffix(".gz") for n in self.names})

    def read(self, name):
        """A file's bytes, decompressed; None when it is absent."""
        n = self.stored(name)
        if n is None:
            return None
        if self.members is not None:
            data = read_member(*self.members[n])
        else:
            with open(os.path.join(self.folder, n), "rb") as fp:
                data = fp.read()
        return isal_gzip.decompress(data) if n.endswith(".gz") else data

    def lines(self, name):
        """A file's lines with their newlines, as open() in text mode gives them; [] when it is absent."""
        data = self.read(name)
        return [] if data is None else list(io.StringIO(data.decode(), newline=None))

