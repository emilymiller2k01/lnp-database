"""
lnp_bench -- evaluation harness for the LNP delivery benchmark.

Built on the comparability layer frozen by Phase 0. Every experiment in Paper 1
runs through this package, so that a number can always be traced back to a
database hash, a split seed and a feature configuration.

Modules
-------
data      load the frozen modellable set; refuses to run on a changed database
features  three independently switchable feature blocks
models    three model classes behind one interface
evaluate  the split protocol and metrics

The central design decision: the response variable is a RANK WITHIN A BLOCK, so
a metric computed across blocks is close to meaningless. Everything here
aggregates within block first.
"""

import os as _os

# Cap BLAS/OpenMP threads before numpy, sklearn or lightgbm import. On a shared
# login node the libraries' defaults take a thread per core and starve everyone
# else; set these in the environment to override inside a scheduler allocation.
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    _os.environ.setdefault(_var, "4")

__version__ = "0.1.0"

FREEZE_PATH = "phase0/FREEZE.md"
DEFAULT_DB = "/scratch/em3g20/lnp_data/lnp_phase0.db"
