"""kraken_filter.py -- Flag contaminant reads among Diamond hits with Kraken2."""

from __future__ import annotations

from collections import Counter
from os import path
from tempfile import TemporaryDirectory

from .common import run_tool
from .core import get_temp_dir, logv
from .diamond_utils import get_head_to_seq

# Bacteria, Archaea, Viruses, Fungi, Homo sapiens.
DEFAULT_TAXA = [2, 2157, 10239, 4751, 9606]
DEFAULT_CONFIDENCE = 0.1


def _clade_roots(report_path: str, roots: set[int]) -> dict[int, int]:
    """Map each reported taxid under one of *roots* to that root.

    The report lists taxa depth-first; depth is the indent of the name, two
    spaces per level.
    """
    taxid_to_root: dict[int, int] = {}
    stack: list[tuple[int, int | None]] = []
    with open(report_path) as fp:
        for line in fp:
            fields = line.rstrip("\n").split("\t")
            name = fields[-1]
            depth = (len(name) - len(name.lstrip(" "))) // 2
            taxid = int(fields[-2])
            while stack and stack[-1][0] >= depth:
                stack.pop()
            root = taxid if taxid in roots else (stack[-1][1] if stack else None)
            stack.append((depth, root))
            if root is not None:
                taxid_to_root[taxid] = root
    return taxid_to_root


def kraken_contaminants(
    nt_db, recipe, nodes, nt_db_path, kraken_db, taxa, confidence, threads,
    scan_threads, out_dir, kraken_bin="kraken2",
) -> tuple[dict, set[int]]:
    """Classify the reads in *nodes* with Kraken2.

    Returns ``(head_to_seq, contaminants)``: the sequence of every node, and
    the nodes classified under one of the *taxa* taxids. Writes
    ``kraken_report.txt`` and ``kraken_contaminants.csv`` into *out_dir*.
    """
    head_to_seq = get_head_to_seq(
        nt_db, recipe, nodes, nt_db_path=nt_db_path, threads=scan_threads,
    )
    report_path = path.join(out_dir, "kraken_report.txt")

    contaminants: set[int] = set()
    per_root: Counter = Counter()
    with TemporaryDirectory(dir=get_temp_dir()) as tmp_dir:
        fasta = path.join(tmp_dir, "hits.fa")
        calls = path.join(tmp_dir, "hits.k2out")
        with open(fasta, "wb") as fp:
            for node, seq in head_to_seq.items():
                fp.write(b">%d\n%b\n" % (node, seq))

        # Memory mapping: only a small read set is looked up, and the page
        # cache carries over to the next taxa instead of reloading the DB.
        run_tool(
            [
                kraken_bin, "--db", kraken_db, "--threads", str(threads),
                "--memory-mapping", "--confidence", str(confidence),
                "--report", report_path, "--output", calls, fasta,
            ],
            "Kraken2",
        )

        taxid_to_root = _clade_roots(report_path, set(taxa))
        with (
            open(calls) as fp,
            open(path.join(out_dir, "kraken_contaminants.csv"), "w") as out,
        ):
            out.write("Node,Taxid,Clade\n")
            for line in fp:
                if line[0] != "C":
                    continue
                _, node, taxid, _ = line.split("\t", 3)
                root = taxid_to_root.get(int(taxid))
                if root is None:
                    continue
                contaminants.add(int(node))
                per_root[root] += 1
                out.write(f"{node},{taxid},{root}\n")

    by_clade = ", ".join(f"taxid {root}: {n}" for root, n in per_root.most_common())
    logv(
        f"Kraken2 flagged {len(contaminants)} of {len(head_to_seq)} hit reads"
        + (f" ({by_clade})" if by_clade else "")
    )
    return head_to_seq, contaminants
