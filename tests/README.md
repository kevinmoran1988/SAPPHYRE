# SAPPHYRE unit tests

Fast, dependency-light unit tests for the pure / deterministic functions in the
`sapphyre` package. Each test imports a function and asserts its output on
small, hand-checkable inputs — no external tools (diamond / hmmer / mafft), no
RocksDB, no pipeline run directories — so the whole suite runs in well under a
second.

## Running

    conda activate sapphyre          # any env with sapphyre installed
    pip install pytest
    pytest -q tests

CI runs the same command on every push / pull request
(`.github/workflows/tests.yml`, Python 3.12).

## What these are

Characterization tests: the initial suite was produced by importing each
candidate function, running it on small inputs, and recording the *real* return
value as the expected result (re-verified in a clean interpreter under two hash
seeds to rule out ordering flakiness). They lock in current behaviour. When you
intentionally change what a function returns, update its assertions.

Add new tests by hand in the matching `test_<module>.py`.
