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
"""

from os import getpid, makedirs, path, remove, replace
from shutil import copyfileobj, rmtree
from subprocess import DEVNULL, PIPE

from isal import igzip as isal_gzip
from sapphyre_tools import delete_empty_columns_pairs

from .common import run_tool
from .parsers import parse_fasta, write_fasta

# Bump when the canonical template or the bathbuild flags change, so stale
# entries from an older layout are ignored rather than reused.
CACHE_VERSION = 1


def cache_dir(orthoset_root):
    """Return the cache folder for a run, alongside ``top`` and ``hmmsearch``."""
    return path.join(orthoset_root, "bhmm")


def clear(bhmm_folder):
    """Drop every cached profile so the next lookup rebuilds from current refs."""
    rmtree(bhmm_folder, ignore_errors=True)


def clear_search_caches(orthoset_root):
    """Drop a run's profile models and hmmsearch tables, both built from top/, once diamond rewrites it."""
    clear(cache_dir(orthoset_root))
    rmtree(path.join(orthoset_root, "hmmsearch"), ignore_errors=True)


def canonical_template(records):
    """Normalise reference records into the one template both stages build from.

    Header text after the first space is dropped and repeat headers are skipped
    (align does both), all-gap columns are removed, and ``*`` is masked to ``X``
    because bathbuild rejects stop codons.  Column count and row order are
    otherwise preserved -- the checksum depends on both.
    """
    seen = set()
    deduped = []
    for header, seq in records:
        header = header.split(" ", 1)[0]
        if header in seen:
            continue
        seen.add(header)
        deduped.append((header, seq))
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
    before they land.
    """
    makedirs(bhmm_folder, exist_ok=True)
    template_path, model_path = entry_paths(bhmm_folder, gene, table)

    records = canonical_template(list(parse_fasta(aln_file, True)))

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

    return template_path, model_path


def ensure_entry(bhmm_folder, gene, aln_file, table):
    """Return the cache entry for ``gene``, building it when absent."""
    return lookup(bhmm_folder, gene, table) or build_entry(
        bhmm_folder, gene, aln_file, table
    )
