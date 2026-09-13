"""SAPPHYRE: an assembly-less solution for processing high-throughput
sequencing reads for phylogenetics.
"""

import os

# numpy's BLAS backend sizes a thread pool to the core count on import, and
# nothing here uses BLAS. Must be set before the first numpy import.
_THREAD_VARS = (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
)
# All or nothing: if any is already set, the choice is the operator's.
if not any(_v in os.environ for _v in _THREAD_VARS):
    for _v in _THREAD_VARS:
        os.environ[_v] = "1"
    del _v

# Single source of truth for the package version. pyproject.toml reads this
# via [tool.setuptools.dynamic]; the CLI prints it in --help and --version.
__version__ = "0.10.00"
