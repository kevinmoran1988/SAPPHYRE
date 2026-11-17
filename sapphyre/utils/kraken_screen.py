"""kraken_screen.py -- Remove contaminant reads from prepared sequences databases with one Kraken2 pass.

Two steps. ``classify_taxa`` streams every read taxon's batches out of RocksDB into a single Kraken2 process and
writes each taxon's kicks (reads under a dropped clade) to ``kraken_kicks.tsv.gz`` in the taxon folder as soon as
that taxon's output is complete, then ``kraken_kicks.json`` (summary). It does not change the reads. ``apply_kicks``
reads the saved kicks and repacks the batches, so removals can be checked first and Kraken2 never reruns.
Genomic taxa are skipped. Unclassified reads are always kept.
"""

from __future__ import annotations

import json
import os
import struct
import subprocess
import tempfile
import threading
import time
from collections import Counter
from pathlib import Path

from isal import igzip as isal_gzip
from wrap_rocks import RocksDB

from .common import sequences_db_path
from .core import logv

SCREEN_KEY = "get:kraken_screen"
KICKS = "kraken_kicks.tsv.gz"
KICKS_JSON = "kraken_kicks.json"
HUMAN = 9606
# A chunked run holds the distinct minimizers of its whole input, so taxa share a run up to this many prepare
# batches (500,000 unique reads each); a larger taxon runs alone.
CHUNK_RUN_BATCHES = 100


def dropped_taxa(taxa, vertebrate=False) -> list[int]:
    """The taxa to drop: with a vertebrate ingroup, human is kept, since the standard Kraken2 databases hold no
    other vertebrate and ingroup reads land on human."""
    return [t for t in taxa if not (vertebrate and t == HUMAN)]


def _strip(batch: bytes, removed: set[bytes]) -> tuple[bytes, int]:
    """Batch minus the records whose ids are in ``removed``, and the number of records dropped."""
    out, dropped = [], 0
    for rec in batch.split(b">")[1:]:
        if rec.split(b"\n", 1)[0] in removed:
            dropped += 1
        else:
            out.append(b">" + rec)
    return b"".join(out), dropped


def _kraken_version(kraken_bin: str) -> str:
    try:
        return subprocess.run([kraken_bin, "--version"], capture_output=True, text=True).stdout.splitlines()[0]
    except (OSError, IndexError):
        return "unknown"


def taxonomy(kraken_db, dropped) -> dict[int, tuple[str, int | None]]:
    """taxid -> (name, the dropped clade it falls under or None), read from the database's taxo.k2d."""
    b = Path(kraken_db, "taxo.k2d").read_bytes()
    n, name_len, _ = struct.unpack_from("<3Q", b, 8)
    nodes = [struct.unpack_from("<7Q", b, 32 + 56 * i) for i in range(n)]  # parent, child, nchild, name, rank, taxid, god
    names = b[32 + 56 * n: 32 + 56 * n + name_len]
    dropped = set(dropped)
    out = {}
    for i in range(n):
        j, hit = i, None
        while True:
            if nodes[j][5] in dropped:
                hit = nodes[j][5]
            if j == 0 or nodes[j][0] == j:
                break
            j = nodes[j][0]
        off = nodes[i][3]
        out[nodes[i][5]] = (names[off: names.index(b"\0", off)].decode(), hit)
    return out


def classify_taxa(taxa_dirs, kraken_db, taxa, confidence, threads, kraken_bin="kraken2", chunk_size=None) -> bool:
    """Classify the read taxa in ``taxa_dirs`` with one Kraken2 run and save each taxon's kicks.

    One sequences db is open at a time. Batches go to Kraken2's stdin unchanged; Kraken2 writes one line per read
    in input order. The feeder records a taxon's read count before it sends the next taxon, so the reader knows
    where each taxon ends and only one taxon's kick file is open at a time.
    ``chunk_size`` (GB) loads the Kraken2 table in slices, with one Kraken2 run per taxon; this needs a Kraken2
    build with --chunk-size and gives the same calls as a full load.
    """
    todo = []
    for d in map(Path, taxa_dirs):
        path = sequences_db_path(str(d))
        if not os.path.exists(path):
            continue
        db = RocksDB(path, read_only=True)
        genome = db.get("get:isgenome") == "True"
        status = screen_status(db)
        recipe = [b for b in (db.get("getall:batches") or "").split(",") if b]
        db.close()
        if genome:
            logv(f"Kraken2 screen: {d.name} skipped (genomic input).")
        elif status and status.get("status") == "done":
            logv(f"Kraken2 screen: {d.name} already screened; skipped.")
        elif (d / KICKS_JSON).exists():
            logv(f"Kraken2 screen: {d.name} already classified; kicks kept.")
        elif recipe:
            db = RocksDB(path)
            db.put(SCREEN_KEY, json.dumps({"status": "pending"}))
            db.close()
            todo.append((d, path, recipe))
    if not todo:
        return True

    version = _kraken_version(kraken_bin)
    tax = taxonomy(kraken_db, taxa)
    # A table load is the costly step, so taxa share Kraken2 runs: all of them with a full load, and with
    # chunk_size up to CHUNK_RUN_BATCHES per run so the minimizers held stay bounded.
    def run(todo):
        t0 = time.time()
        logv(f"Kraken2 screen: classifying {len(todo)} read taxa in one Kraken2 run ({version}, db {kraken_db}, "
             f"confidence {confidence}" + (f", {chunk_size} GB slices" if chunk_size else "") + ").")
        errfile = tempfile.TemporaryFile()  # read only at exit; a pipe could fill and stall Kraken2
        proc = subprocess.Popen(
            [kraken_bin, "--db", kraken_db, "--threads", str(threads),
             "--confidence", str(confidence)]
            + (["--chunk-size", str(chunk_size)] if chunk_size else [])
            + ["/dev/stdin"],
            stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=errfile, bufsize=1 << 20,
        )
        counts = []  # reads sent per taxon, in feed order
        write_error = []

        def feed():
            try:
                for _, path, recipe in todo:
                    db = RocksDB(path, read_only=True)
                    n = 0
                    for b in recipe:
                        batch = db.get_bytes(f"ntbatch:{b}")
                        if batch:
                            n += batch.count(b">")
                            proc.stdin.write(batch)
                    db.close()
                    counts.append(n)
                proc.stdin.close()
            except OSError as e:  # Kraken2 died; reported below
                write_error.append(e)

        class Taxon:
            def __init__(self, k):
                self.dir, _, self.recipe = todo[k]
                self.tmp = self.dir / (KICKS + ".tmp")
                self.fp = isal_gzip.open(self.tmp, "wb")
                self.clade, self.named = Counter(), Counter()

            def kick(self, node, taxid):
                name, root = tax.get(taxid, (str(taxid), None))
                if root is not None:
                    self.fp.write(b"%s\t%d\t%d\n" % (node, taxid, root))
                    self.clade[root] += 1
                    self.named[name] += 1

            def finish(self, reads):
                self.fp.close()
                os.replace(self.tmp, self.dir / KICKS)
                removed = sum(self.clade.values())
                summary = {"kraken": version, "db": str(kraken_db), "confidence": confidence, "dropped_taxa": list(taxa),
                           "reads_in": reads, "removed": removed,
                           "removed_by_clade": {tax[c][0]: m for c, m in self.clade.most_common()},
                           "top_removed": self.named.most_common(5), "recipe": self.recipe}
                (self.dir / (KICKS_JSON + ".tmp")).write_text(json.dumps(summary))
                os.replace(self.dir / (KICKS_JSON + ".tmp"), self.dir / KICKS_JSON)
                logv(f"Kraken2 screen: {self.dir.name}: {removed} of {reads} reads to remove"
                     + (f" ({', '.join(f'{c}: {m}' for c, m in summary['removed_by_clade'].items())})" if removed else "") + ".")

        writer = threading.Thread(target=feed)
        writer.start()
        k, start, total, cur = 0, 0, 0, Taxon(0)
        for line in proc.stdout:
            while k < len(counts) and total >= start + counts[k]:  # this line belongs to a later taxon
                cur.finish(counts[k])
                start += counts[k]
                k += 1
                cur = Taxon(k)
            if line[0] == 67:  # "C"
                f = line.split(b"\t", 3)
                cur.kick(f[1], int(f[2]))
            total += 1
        writer.join()
        proc.wait()
        errfile.seek(0)
        err = errfile.read().decode(errors="replace")
        errfile.close()
        if proc.wait() != 0 or write_error or len(counts) != len(todo) or total != sum(counts):
            cur.fp.close()
            cur.tmp.unlink(missing_ok=True)
            logv(f"ERROR: Kraken2 screen failed at {cur.dir.name}; taxa before it keep their kicks.\n{err[-2000:]}", level=0)
            return False
        while True:
            cur.finish(counts[k])
            k += 1
            if k == len(todo):
                logv(f"Kraken2 screen: Kraken2 run over {len(todo)} read taxa took {time.time() - t0:.1f}s.")
                return True
            cur = Taxon(k)

    groups = [todo]
    if chunk_size:
        groups, n = [[]], 0
        for t in todo:
            if groups[-1] and n + len(t[2]) > CHUNK_RUN_BATCHES:
                groups.append([]); n = 0
            groups[-1].append(t); n += len(t[2])
    for group in groups:
        if not run(group):
            return False
    return True


def apply_kicks(taxa_dirs, vertebrate=False) -> bool:
    """Remove the saved kicks from each taxon's sequences db and record the screen. Taxa without kicks are skipped.

    With ``vertebrate``, kicks under human are left in, so kicks saved with the default taxa can be applied to a
    vertebrate ingroup without classifying again.
    """
    ok = True
    for d in map(Path, taxa_dirs):
        if not (d / KICKS_JSON).exists():
            continue
        path = sequences_db_path(str(d))
        summary = json.loads((d / KICKS_JSON).read_text())
        recipe = summary.pop("recipe")
        db = RocksDB(path)
        status = screen_status(db)
        if status and status.get("status") == "done":
            db.close()
            continue
        if [b for b in (db.get("getall:batches") or "").split(",") if b] != recipe:
            db.close()
            logv(f"ERROR: Kraken2 screen: {d.name} batches changed since classification; kicks not applied.", level=0)
            ok = False
            continue
        keep = b"%d" % HUMAN if vertebrate else None
        removed = set()
        with isal_gzip.open(d / KICKS, "rb") as fp:
            for line in fp:
                node, _, clade = line.rstrip(b"\n").split(b"\t")
                if clade != keep:
                    removed.add(node)
        dropped = 0
        if removed:
            kept_recipe = []
            for b in recipe:
                batch = db.get_bytes(f"ntbatch:{b}")
                if not batch:
                    kept_recipe.append(b)
                    continue
                new, n = _strip(batch, removed)
                dropped += n
                if n:
                    if new:
                        db.put_bytes(f"ntbatch:{b}", new)
                    else:
                        db.delete(f"ntbatch:{b}")
                        continue
                kept_recipe.append(b)
            db.put("getall:batches", ",".join(kept_recipe))
            db.compact_range()
        if dropped != len(removed):
            logv(f"WARNING: Kraken2 screen: {d.name}: {len(removed)} kicks, {dropped} reads removed.", level=0)
        if vertebrate:
            summary["dropped_taxa"] = dropped_taxa(summary["dropped_taxa"], True)
            summary["removed_by_clade"] = {k: v for k, v in summary["removed_by_clade"].items() if k != "Homo sapiens"}
            summary["top_removed"] = [x for x in summary["top_removed"] if x[0] != "Homo sapiens"]
        summary = {"status": "done", **summary, "vertebrate_ingroup": vertebrate, "removed": dropped}
        db.put(SCREEN_KEY, json.dumps(summary))
        db.close()
        _add_to_report(d, summary)
        logv(f"Kraken2 screen: {d.name}: removed {dropped} of {summary['reads_in']} reads.")
    return ok


def screen_taxa(taxa_dirs, kraken_db, taxa, confidence, threads, kraken_bin="kraken2", vertebrate=False,
                chunk_size=None) -> bool:
    """Classify, then apply the kicks."""
    return classify_taxa(taxa_dirs, kraken_db, dropped_taxa(taxa, vertebrate), confidence, threads, kraken_bin,
                         chunk_size) \
        and apply_kicks(taxa_dirs, vertebrate)


def _add_to_report(taxon_dir, summary):
    """Add the screen summary to the taxon's <taxon>_qual.json, when prepare wrote one."""
    for qual in Path(taxon_dir).glob("*_qual.json"):
        try:
            report = json.loads(qual.read_text())
            report["contaminant_screen"] = summary
            qual.write_text(json.dumps(report, indent=1))
        except (OSError, ValueError):
            pass


def screen_status(nt_db) -> dict | None:
    """The screen record of an open sequences db, or None if it was never screened."""
    raw = nt_db.get(SCREEN_KEY)
    return json.loads(raw) if raw else None
