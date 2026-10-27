"""auto's end-of-run classification: success, partial failure or failure."""

from sapphyre.auto import _run_outcome
from sapphyre.utils.common import PARTIAL


def test_nothing_failed():
    assert _run_outcome({"in/A": {"A/t1.fa"}}, {}, {}) is True


def test_one_taxon_of_two_failed():
    failed = {"A/t1.fa": ("diamond", "x")}
    assert _run_outcome({"in/A": {"A/t1.fa", "A/t2.fa"}}, failed, {}) is PARTIAL


def test_every_taxon_failed():
    failed = {"A/t1.fa": ("diamond", "x"), "A/t2.fa": ("align", "x")}
    assert _run_outcome({"in/A": {"A/t1.fa", "A/t2.fa"}}, failed, {}) is False


def test_whole_input_failed_beside_a_good_one():
    failed_inputs = {"in/A": ("outlier", "x")}
    failed = {"in/A": ("outlier", "x")}
    attempted = {"in/A": {"A/t1.fa"}, "in/B": {"B/t1.fa"}}
    assert _run_outcome(attempted, failed, failed_inputs) is PARTIAL


def test_input_that_never_ran_is_not_a_success():
    # A missing input never reaches attempted_taxa, so it cannot make the run partial.
    failed_inputs = {"in/A": ("prepare", "x")}
    failed = {"in/A": ("prepare", "x")}
    assert _run_outcome({"in/A": set()}, failed, failed_inputs) is False


def test_prepare_only_input_counts_as_one_unit():
    failed_inputs = {"in/A": ("prepare", "x")}
    failed = {"in/A": ("prepare", "x")}
    attempted = {"in/A": set(), "in/B": set()}
    assert _run_outcome(attempted, failed, failed_inputs) is PARTIAL


def test_merge_failure_keeps_the_taxon_out_of_iterate(tmp_path, monkeypatch, capsys):
    import sys

    import sapphyre.__main__ as cli
    from sapphyre import aligner, consensus_merge, hmmsearch, iterate, outlier
    from sapphyre.genomic import diamond, reporter

    monkeypatch.chdir(tmp_path)
    (tmp_path / "raw" / "batch1").mkdir(parents=True)
    for t in ("taxA.fa", "taxB.fa"):
        (tmp_path / "datasets" / "batch1" / t / "sequences").mkdir(parents=True)
        (tmp_path / "datasets" / "batch1" / t / "sequences" / "genomic.json").write_text('{"is_genome": true}')
    merged, iterated = [], []
    monkeypatch.setattr(cli, "_reexec_with_jemalloc", lambda: None)
    # cli.main sets these; restore them after the test
    for var in ("SAPPHYRE_ALT_SPLICE_CLUSTER", "POLARS_MAX_THREADS"):
        monkeypatch.delenv(var, raising=False)
    monkeypatch.setattr(cli, "_check_required_binaries", lambda _a: None)
    for mod in (diamond, hmmsearch, reporter, aligner, outlier):
        monkeypatch.setattr(mod, "main", lambda *_a, **_k: True)
    # taxA's merge skips it (as with no outlier output); taxB merges
    monkeypatch.setattr(consensus_merge, "main",
                        lambda a: merged.append(a.INPUT) or not a.INPUT.endswith("taxA.fa"))
    monkeypatch.setattr(iterate, "main", lambda a: iterated.append(list(a.INPUT)) or True)
    monkeypatch.setattr(sys, "argv", ["sapphyre", "-gfm", "multi", "-os", "orth", "auto",
                                      "--start", "merge", "--iterate", "2", "raw/batch1"])
    cli.main()
    # round 2 then stops at the stubbed run's missing orthoset; only round 1 matters here
    assert iterated == [["datasets/batch1/taxB.fa"]]
    assert merged.count("datasets/batch1/taxA.fa") == 1
    assert "datasets/batch1/taxA.fa: failed at merge" in capsys.readouterr().out
