# Reproducing the helper-channel checks

Keep both JSON arrays beside the two Python scripts. Each script resolves the
filenames relative to its own location. There are no network reads or generated
inputs.

## Exact checks

With Python 3.10 or newer, run

```sh
python exact.py
```

Only the standard library is needed. Compare stdout with
[expected-exact.txt](expected-exact.txt). The SHA-256 values use the compact
ASCII JSON array of reduced rational strings, so reformatting the files has no
effect. The last line reports success only after both witnesses pass. A failed
identity or rank test raises an exception and gives a nonzero exit code.

## Optional numerical checks

Use a Python environment with NumPy installed. The recorded run used Python
3.12.10 and NumPy 2.4.6. To reproduce that environment on Python 3.12, run

```sh
python -m pip install numpy==2.4.6
python stress.py
```

The script sets the usual BLAS thread limits to one inside its own process.
[example-stress.txt](example-stress.txt) records one run. Floating-point
libraries can change the last digits and the local minima found by the search.
The script reports very small squared overlaps explicitly. An exception means
that a numerical consistency check failed.

The [replication report](report.md) explains the finite certificates, the
argument for arbitrary tensor powers, the Bell code, and the numerical warnings.
