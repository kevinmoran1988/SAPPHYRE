"""Per-gene BATH profile cache shared by hmmsearch and align.

An entry is a pair: the gzipped ``.bhmm.gz`` model and the exact MSA it was
built from, gzipped as ``.template.afa.gz``.  BATH reads a ``.gz`` model directly
through ``gzip -dc``; align unpacks the template to scratch for ``--mapali``.
``bathalign --mapali`` recomputes that MSA's checksum and dies with
``--mapali MSA <f> isn't same as the one HMM came from (checksum mismatch)``
when it disagrees, so the two only ever travel together.

The checksum covers residue codes, gap columns and row order -- not names -- so
the canonical template below may rewrite headers freely but must not touch
columns or ordering.

hmmsearch is the only producer: it reads ``<orthoset_root>/top/<gene>.aln.fa``,
which is the same file align resolves its iteration-1 references from, so
align's pass 1 gets a hit for free.  Iteration 2 merges ``iteration<N>_*_group*``
references and realigns them, and exonfill builds from the resolve references,
so both build their own models and neither reads this cache.  Diamond clears it
whenever it rewrites ``top/``, so an entry always matches the current references.

Template rows are sorted by header, so libraries that picked the same references
build the same model whatever order they ranked them in.  With a shared cache
(``--bhmm-cache``) each model is built once, in a folder named by a hash of the
gene, codon table, cache version and template, and the run's folder holds hard
links to it.  A marker file in the run's folder names the shared folder; a
marked folder is never tarred, since a tar would copy the linked files.
"""

import hashlib
from os import getpid, link, listdir, makedirs, path, remove, replace
from shutil import copyfile, copyfileobj, rmtree
from subprocess import DEVNULL, PIPE

from isal import igzip as isal_gzip
from sapphyre_tools import delete_empty_columns_pairs

from .checkpoint import SHARED_MARKER, ensure_flat_available
from .common import run_tool
from .parsers import parse_fasta, write_fasta

# Bump when the canonical template or the bathbuild flags change, so stale
# entries from an older layout are ignored rather than reused.
# 2: template rows sorted by header.
CACHE_VERSION = 2


def cache_dir(orthoset_root):
    """Return the cache folder for a run, alongside ``top`` and ``hmmsearch``."""
    return path.join(orthoset_root, "bhmm")


def clear(bhmm_folder):
    """Drop every cached profile so the next lookup rebuilds from current refs."""
    rmtree(bhmm_folder, ignore_errors=True)


def prepare(bhmm_folder, shared_dir=None):
    """Ready a run's cache for hmmsearch.

    Unpacks a sealed folder, drops entries of other cache versions and, with
    ``shared_dir``, marks the folder as linked to that shared cache.  A folder
    already marked stays linked when ``shared_dir`` is not given.
    """
    ensure_flat_available(bhmm_folder)
    makedirs(bhmm_folder, exist_ok=True)
    current = f".v{CACHE_VERSION}."
    for name in listdir(bhmm_folder):
        if name != SHARED_MARKER and current not in name:
            remove(path.join(bhmm_folder, name))
    if shared_dir:
        shared_dir = path.abspath(shared_dir)
        makedirs(shared_dir, exist_ok=True)
        with open(path.join(bhmm_folder, SHARED_MARKER), "w") as fp:
            fp.write(shared_dir + "\n")


def shared_dir_of(bhmm_folder):
    """The shared cache a run's folder is linked to, or None."""
    marker = path.join(bhmm_folder, SHARED_MARKER)
    if not path.isfile(marker):
        return None
    with open(marker) as fp:
        return fp.read().strip() or None


def clear_search_caches(orthoset_root):
    """Drop a run's profile models and hmmsearch tables, both built from top/, once diamond rewrites it."""
    clear(cache_dir(orthoset_root))
    rmtree(path.join(orthoset_root, "hmmsearch"), ignore_errors=True)


def canonical_template(records):
    """Normalise reference records into the one template both stages build from.

    Header text after the first space is dropped and repeat headers are skipped
    (align does both), rows are sorted by header, all-gap columns are removed,
    and ``*`` is masked to ``X`` because bathbuild rejects stop codons.  Columns
    are otherwise preserved.  The template is what align hands to ``--mapali``,
    so its row order is the one the checksum sees.
    """
    seen = set()
    deduped = []
    for header, seq in records:
        header = header.split(" ", 1)[0]
        if header in seen:
            continue
        seen.add(header)
        deduped.append((header, seq))
    deduped.sort(key=lambda record: record[0])
    deduped = delete_empty_columns_pairs(deduped)
    return [(header, seq.replace("*", "X")) for header, seq in deduped]


def entry_paths(bhmm_folder, gene, table):
    """Return ``(template_path, model_path)`` for a gene, existing or not.

    The codon table is in the name: bathsearch aborts when its ``--ct``
    disagrees with the model's baked-in ``CODON TABLE``, so a table change must
    miss rather than reuse.
    """
    stem = path.join(bhmm_folder, f"{gene}.ct{table}.v{CACHE_VERSION}")
    return f"{stem}.template.afa.gz", f"{stem}.bhmm.gz"


def lookup(bhmm_folder, gene, table):
    """Return an existing ``(template_path, model_path)`` pair, or ``None``.

    A half-written entry reads as a miss -- a model without its template is
    unusable, and vice versa.  Uncompressed files from an older run still
    count as a hit.
    """
    if not bhmm_folder:
        return None
    template_path, model_path = entry_paths(bhmm_folder, gene, table)
    for template in (template_path, template_path.removesuffix(".gz")):
        if path.isfile(template):
            break
    else:
        return None
    for candidate in (model_path, model_path.removesuffix(".gz")):
        if path.isfile(candidate):
            return template, candidate
    return None


def build_entry(bhmm_folder, gene, aln_file, table):
    """Build the cache entry for ``gene`` and return ``(template, model)``.

    Both files land via ``replace`` so a crashed build can't leave a torn pair
    for the next stage to pick up.  Unlike the align-only models built inside
    ``hmm_align``, this one keeps the full E-value fits: bathsearch reads those
    STATS lines.  bathbuild only handles plain text, so both are gzipped here
    before they land.  In a folder linked to a shared cache the pair is built
    there once and hard-linked in.
    """
    makedirs(bhmm_folder, exist_ok=True)
    template_path, model_path = entry_paths(bhmm_folder, gene, table)

    records = canonical_template(list(parse_fasta(aln_file, True)))

    shared = shared_dir_of(bhmm_folder)
    if not shared:
        _build(records, template_path, model_path, gene, table)
        return template_path, model_path

    text = "".join(f">{header}\n{seq}\n" for header, seq in records)
    digest = hashlib.sha1(f"{gene}\n{table}\n{CACHE_VERSION}\n{text}".encode()).hexdigest()
    stem = path.join(shared, digest[:2], digest)
    shared_template, shared_model = f"{stem}.template.afa.gz", f"{stem}.bhmm.gz"
    if not (path.isfile(shared_template) and path.isfile(shared_model)):
        makedirs(path.dirname(stem), exist_ok=True)
        _build_shared(records, shared_template, shared_model, gene, table)
    # Template first, as in _build: a reader that sees the model must also see its pair.
    _link(shared_template, template_path)
    _link(shared_model, model_path)
    return template_path, model_path


def _build_shared(records, template_path, model_path, gene, table):
    """Build a shared pair beside its final paths, then add each file only if no other worker has.

    Replacing a file another library already links to would leave that library a private copy, so
    a file that exists wins; the pair stays consistent because the template is the same either way.
    """
    tag = f".{getpid()}.new"
    _build(records, template_path + tag, model_path + tag, gene, table)
    for built, final in ((template_path + tag, template_path), (model_path + tag, model_path)):
        try:
            link(built, final)
        except FileExistsError:
            pass
        remove(built)


def _link(source, target):
    """Hard-link ``source`` to ``target`` atomically; copy when they are on different filesystems."""
    tmp = f"{target}.{getpid()}.tmp"
    try:
        link(source, tmp)
    except OSError:
        copyfile(source, tmp)
    replace(tmp, target)


def _build(records, template_path, model_path, gene, table):
    """Write ``records`` and the bathbuild model built from them to the two paths, gzipped."""
    # Per-process suffix so concurrent workers can't collide on a temp name.
    template_plain = f"{template_path}.{getpid()}.plain.tmp"
    template_tmp = f"{template_path}.{getpid()}.tmp"
    plain_tmp = f"{model_path}.{getpid()}.plain.tmp"
    model_tmp = f"{model_path}.{getpid()}.tmp"
    try:
        write_fasta(template_plain, records)
        run_tool(
            [
                "bathbuild",
                "--informat",
                "afa",
                "--cpu",
                "1",
                "--ct",
                str(table),
                "-n",
                gene,
                plain_tmp,
                template_plain,
            ],
            "bathbuild",
            context=f"for {gene}",
            stdout=DEVNULL,
            stderr=PIPE,
        )
        # Both are plain ASCII and compress well.
        for source, target in ((template_plain, template_tmp), (plain_tmp, model_tmp)):
            with open(source, "rb") as plain, isal_gzip.open(target, "wb") as packed:
                copyfileobj(plain, packed)
        # Template first: a reader that sees the model must also see its pair.
        replace(template_tmp, template_path)
        replace(model_tmp, model_path)
    finally:
        for leftover in (template_plain, template_tmp, plain_tmp, model_tmp):
            if path.exists(leftover):
                remove(leftover)


def ensure_entry(bhmm_folder, gene, aln_file, table):
    """Return the cache entry for ``gene``, building it when absent."""
    return lookup(bhmm_folder, gene, table) or build_entry(
        bhmm_folder, gene, aln_file, table
    )
