"""EvoRate: dN/dS (omega) between coding sequences, selection tests and sliding windows."""
import os as _os

# The likelihood fits do thousands of small (61 x 61) eigen-decompositions; multi-threaded BLAS makes
# them several times slower, so EvoRate asks for one BLAS thread unless the user chose otherwise.
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    _os.environ.setdefault(_v, "1")

__version__ = "0.1.0"
