"""Run all checks in a fixed order with one thread per BLAS implementation."""

import os

if not __debug__:
    raise SystemExit("Run without -O. These checks use Python assertions.")

for var in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
            "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[var] = "1"

import sys
import numpy
import scipy

import biased
import endpoint_exact
import endpoint_search
import finite_flags
import interior
import shells


def main():
    print(f"Python {sys.version.split()[0]}, NumPy {numpy.__version__}, SciPy {scipy.__version__}")
    for module in (endpoint_exact, endpoint_search, interior, finite_flags, biased, shells):
        print(f"\n== {module.__name__} ==")
        module.main()


if __name__ == "__main__":
    main()
