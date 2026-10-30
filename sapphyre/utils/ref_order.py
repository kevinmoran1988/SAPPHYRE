"""Coherent reference order for genes with more references than one profile holds.

Makeref stores each over-cap gene's order once (``getall:reforder``); a genome
cuts its own hit references from that order into groups of similar references.
"""

from isal import igzip as isal_gzip
import os
import subprocess
from collections import defaultdict
from multiprocessing import Pool
from tempfile import TemporaryDirectory

import numpy as np
from scipy.cluster.hierarchy import leaves_list, linkage
from scipy.spatial.distance import squareform

from .common import famsa_align
from .core import get_temp_dir

GROUP_CAP = 200
REPRESENTATIVES_OVER = 1200
_COLUMNS = 600
_MIN_SHARED = 30


def leaf_order(aln, names):
    """Average-linkage leaf order of ``names`` on identity over the most occupied columns."""
    if len(names) < 3:
        return list(names)
    arr = np.array([np.frombuffer(aln[h].encode(), dtype=np.uint8) for h in names])
    res = arr != ord("-")
    cols = np.argsort(-res.sum(0), kind="stable")[:_COLUMNS]
    arr, res = arr[:, cols], res[:, cols]
    n = len(names)
    dist = np.ones((n, n), dtype=np.float32)
    for i in range(n):
        both = res[i] & res
        cov = both.sum(1)
        same = ((arr[i] == arr) & both).sum(1)
        ok = cov >= _MIN_SHARED
        dist[i, ok] = 1 - same[ok] / cov[ok]
    dist = (dist + dist.T) / 2
    np.fill_diagonal(dist, 0)
    return [names[j] for j in leaves_list(linkage(squareform(dist, checks=False), "average"))]


def _representatives(seqs, work):
    """DIAMOND-cluster representatives at 40% identity, each with its members."""
    fa = os.path.join(work, "refs.fa")
    with open(fa, "w") as fp:
        for header, seq in seqs.items():
            fp.write(f">{header}\n{seq}\n")
    db = os.path.join(work, "refs")
    subprocess.run(["diamond", "makedb", "--in", fa, "-d", db, "--quiet", "--threads", "1"], check=True)
    out = os.path.join(work, "clusters.tsv")
    subprocess.run(
        ["diamond", "cluster", "--db", db + ".dmnd", "--approx-id", "40", "--member-cover", "70",
         "--out", out, "--threads", "1", "--quiet"],
        check=True, stderr=subprocess.DEVNULL,
    )
    members = defaultdict(list)
    with open(out) as fp:
        for line in fp:
            rep, member = line.rstrip("\n").split("\t")[:2]
            members[rep].append(member)
    return members


def coherent_order(seqs):
    """Leaf order of a gene's references ({header: ungapped seq}), aligned with FAMSA here."""
    aln = dict(famsa_align(list(seqs.items())))
    names = list(aln)
    if len(names) <= REPRESENTATIVES_OVER:
        return leaf_order(aln, names)
    with TemporaryDirectory(dir=get_temp_dir()) as work:
        members = _representatives(seqs, work)
    order = []
    for rep in leaf_order(aln, list(members)):
        order.append(rep)
        order.extend(m for m in members[rep] if m != rep)
    seen = set(order)
    return order + [h for h in names if h not in seen]


def cut_order(order, present, cap=GROUP_CAP):
    """``present`` references in ``order`` cut into ceil(n / cap) consecutive, balanced groups.

    References missing from ``order`` go last, in their given order.
    """
    present = list(dict.fromkeys(present))
    wanted = set(present)
    ordered = [h for h in order if h in wanted]
    placed = set(ordered)
    ordered += [h for h in present if h not in placed]
    n = len(ordered)
    if n == 0:
        return []
    k = -(-n // cap)
    size = -(-n // k)
    return [ordered[i:i + size] for i in range(0, n, size)]


def _read_ungapped(path):
    opener = isal_gzip.open if path.endswith(".gz") else open
    seqs, header = {}, None
    with opener(path, "rt") as fp:
        for line in fp:
            line = line.strip()
            if line.startswith(">"):
                header = line[1:].split(" ", 1)[0]
                seqs[header] = []
            elif header is not None:
                seqs[header].append(line)
    return {h: "".join(s).replace("-", "") for h, s in seqs.items()}


def _gene_order(item):
    gene, path = item
    seqs = _read_ungapped(path)
    if len(seqs) <= GROUP_CAP:
        return None
    return gene, coherent_order(seqs)


def reference_files(orthoset_path):
    """Each gene's reference file, from the same folder the top references read."""
    src, suffix = os.path.join(orthoset_path, "raw"), ".fa"
    for folder in ("final", "cleaned", "trimmed", "aln"):
        candidate = os.path.join(orthoset_path, folder)
        if os.path.isdir(candidate):
            src, suffix = candidate, ".aln.fa"
            break
    files = {}
    for name in sorted(os.listdir(src)):
        if name.endswith(suffix) or name.endswith(suffix + ".gz"):
            files[name.split(suffix)[0]] = os.path.join(src, name)
    return files


def orthoset_orders(orthoset_path, processes=1):
    """{gene: reference order} for every gene with more than GROUP_CAP references."""
    items = list(reference_files(orthoset_path).items())
    if processes > 1:
        with Pool(processes) as pool:
            results = pool.map(_gene_order, items)
    else:
        results = [_gene_order(i) for i in items]
    return dict(r for r in results if r)
