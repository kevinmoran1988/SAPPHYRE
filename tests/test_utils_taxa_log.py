"""Hand-written tests for the per-taxa log sink (set_taxa_log)."""

import argparse
import json
import os

from sapphyre.utils.common import run_tool, set_taxa_log
from sapphyre.utils.core import close_log_file, logv


def _taxa(root, name, genome=False):
    """Build a taxa dir the way prepare leaves it."""
    taxa = root / name
    (taxa / "sequences").mkdir(parents=True)
    if genome:
        (taxa / "sequences" / "genomic.json").write_text(json.dumps({"is_genome": True}))
    return taxa


def _args(**kw):
    return argparse.Namespace(**{"orthoset": "holom", "log_file": None, **kw})


def test_reads_taxa_logs_under_its_orthoset(tmp_path):
    taxa = _taxa(tmp_path, "SRR1.fa")
    try:
        set_taxa_log(str(taxa), _args())
        logv("reads line", level=0)
    finally:
        close_log_file()
    assert "reads line" in (taxa / "holom" / "logs" / "run.log").read_text()


def test_genome_taxa_logs_under_its_iteration(tmp_path):
    taxa = _taxa(tmp_path, "GCA_1.fa", genome=True)
    try:
        set_taxa_log(str(taxa), _args())
        logv("genome line", level=0)
    finally:
        close_log_file()
    log = taxa / "holom" / "iteration1" / "logs" / "run.log"
    assert "genome line" in log.read_text()


def test_tool_output_follows_the_taxa(tmp_path):
    taxa = _taxa(tmp_path, "GCA_2.fa", genome=True)
    try:
        set_taxa_log(str(taxa), _args())
        run_tool(["bash", "-c", "echo from-tool"])
    finally:
        close_log_file()
    log = taxa / "holom" / "iteration1" / "logs" / "run.log"
    assert "from-tool" in log.read_text()


def test_container_with_one_taxa_resolves_to_it(tmp_path):
    taxa = _taxa(tmp_path / "dataset", "GCA_3.fa", genome=True)
    try:
        set_taxa_log(str(tmp_path / "dataset"), _args())
        logv("resolved", level=0)
    finally:
        close_log_file()
    assert "resolved" in (taxa / "holom" / "iteration1" / "logs" / "run.log").read_text()


def test_container_with_many_taxa_is_left_alone(tmp_path):
    kept = _taxa(tmp_path, "kept.fa")
    dataset = tmp_path / "dataset"
    _taxa(dataset, "a.fa")
    _taxa(dataset, "b.fa")
    try:
        set_taxa_log(str(kept), _args())
        set_taxa_log(str(dataset), _args())  # ambiguous: keeps the open sink
        logv("still kept", level=0)
    finally:
        close_log_file()
    assert "still kept" in (kept / "holom" / "logs" / "run.log").read_text()
    assert not (dataset / "logs").exists()


def test_log_file_flag_overrides_the_taxa_log(tmp_path):
    taxa = _taxa(tmp_path, "GCA_4.fa", genome=True)
    override = tmp_path / "elsewhere" / "run.log"
    try:
        set_taxa_log(str(taxa), _args(log_file=str(override)))
        logv("override", level=0)
    finally:
        close_log_file()
    assert "override" in override.read_text()
    assert not (taxa / "holom").exists()


def test_missing_dir_is_a_noop(tmp_path):
    close_log_file()
    set_taxa_log(str(tmp_path / "nope"), _args())
    logv("no sink", level=0)
    assert not os.path.exists(tmp_path / "nope")


def test_stage_dispatch_opens_the_taxa_log(tmp_path):
    """__main__ sets the sink at its taxa boundary, before the stage runs."""
    from sapphyre.__main__ import iterate_args_per_input

    taxa = _taxa(tmp_path / "dataset", "GCA_5.fa", genome=True)
    args = _args(INPUT=[str(tmp_path / "dataset")], func=None, formathelp=None)
    try:
        for per_taxa, is_genome in iterate_args_per_input(args):
            assert is_genome
            logv(f"dispatched {os.path.basename(per_taxa.INPUT)}", level=0)
    finally:
        close_log_file()
    log = taxa / "holom" / "iteration1" / "logs" / "run.log"
    assert "dispatched GCA_5.fa" in log.read_text()


def test_stage_dispatch_reads_the_genome_flag_only(tmp_path):
    """A sequences DB that says genome does not make a taxon a genome without the flag."""
    from wrap_rocks import RocksDB

    from sapphyre.__main__ import iterate_args_per_input
    from sapphyre.utils.common import sequences_db_path

    taxa = _taxa(tmp_path / "dataset", "GCA_6.fa")
    db = RocksDB(sequences_db_path(str(taxa)))
    db.put("get:isgenome", "True")
    db.close()
    args = _args(INPUT=[str(tmp_path / "dataset")], func=None, formathelp=None)
    try:
        assert [g for _a, g in iterate_args_per_input(args)] == [False]
    finally:
        close_log_file()
    assert not (taxa / "sequences" / "genomic.json").exists()
