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
