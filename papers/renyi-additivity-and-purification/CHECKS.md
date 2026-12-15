# Reproducing the Rényi checks

Start each command block in the directory containing this guide. The commands use `python` for the selected interpreter. The reference runs used CPython 3.12.10 on Windows x86-64. Each successful command exits with status zero and writes its report to standard output.

Keep assertions enabled. Omit `-O` and `-OO` and leave `PYTHONOPTIMIZE` unset. The scripts that use assertions stop if Python disables them. The remaining scripts use explicit exceptions. The `-B` flag suppresses bytecode files, `-X utf8` selects UTF-8, and `-S` skips site packages for the standard-library checks.

## Exact arithmetic and interval bounds

These commands require Python 3.10 or later and use only the standard library.

```sh
cd checks
python -B -X utf8 -S checks.py --compare
python -B -X utf8 -S small.py
python -B -X utf8 -S check_18.py
python -B -X utf8 -S axial_exact.py
python -B -X utf8 -S check_ep_precision.py --bits 768
python -B -X utf8 -S check_ep_precision.py --bits 1024
python -B -X utf8 -S check_ep_precision.py --bits 1536
cd ..
```

### Twelve finite checks

[checks.py](checks/checks.py) compares its report line by line with [expected.txt](checks/expected.txt). A mismatch prints a diff and exits with a nonzero status. The final line on success is `PASS: 12 finite checks`.

The checks cover particular identities, examples and constants. For instance, the parity test bounds the full **diagonal** family at a Bell weight ratio of $10:1$. The separate two-qubit certificate below uses $9:1$. Neither calculation verifies the general limiting arguments.

### Two qubits at order 3/5

[small.py](checks/small.py) checks the rational bounds in [Section 1.1](src/small.tex), independently of Appendix A. Here `F1` and `F2` denote the one- and two-copy maxima.

```text
Normalization polynomial passed.
Both quadratics passed on [0,3/5].
Both quadratics passed on [3/5,1].
F1^2 < 0.47266 < 0.47367 < F2.
Certified gap F2 - F1^2 > 101/100000 > 1/1000.
```

### Order one half in local dimension 18

[check_18.py](checks/check_18.py) verifies the block contractions, coefficients and margins in the [alternative endpoint proof](checks/endpoint.md). The proof establishes the upper bound for all complex one-copy inputs. The script checks the arithmetic, including the margin after adding tracial noise of weight $10^{-60}$.

```text
label multiplicities {'minus': 9, 'plus': 18, 'L00': 9, 'z01': 18, 'L01': 9, 'L10': 9, 'L11': 9}
tracial partial traces and connected 36-cycle verified
g0 10000000026600000017689/90000000000000000098748
unnormalized one-copy coefficients for D^2 and C 54653323321/35640 1/1100
all 49 pairs of block types verified by direct contraction
three root squaring slacks 35725351/2500000000000000 873479/156250000000000 50799/156250000000000
unnormalized two-copy gain > 10213371/1953125000
normalized squared fidelity margin > 99/1000000000000000000000000000
after perturbation margin > 49/500000000000000000000000000
```

### Scalar bounds for the one-copy Bell optimum

[axial_exact.py](checks/axial_exact.py) checks rational inequalities for the two laws following [Theorem A.1](src/axial.tex). The reduction to one scalar and the uniqueness arguments are analytic.

```text
Tracial threshold at p=3/4 is in (0.565,0.566). Nontracial at p=9/10 and a=3/5.
2.21611290 < t < 2.21611291. 0.68628420 < F < 0.68628422. F^2 < 0.47098604.
```

### Seven-label purification calculation

[check_ep_precision.py](checks/check_ep_precision.py) encloses the quantities in [Section 9.6](src/purification.tex). Compare all 36 lines with [expected_precision.txt](checks/expected_precision.txt). The only change at 1,024 or 1,536 bits is the root precision in the first line. Every run ends in `PASS`.

The [calculation notes](checks/precision.md) distinguish a trial comparison from a bound on the optimum. The script assumes Lemma 9.2 and evaluates independent uniform labels. It supplies no finite register size and does not test the illustrative dimension extrapolations.

## Floating-point checks

The reference environment uses NumPy 2.4.6 and SciPy 1.18.1. To install those versions in a selected Python 3.12 virtual environment, run `python -m pip install numpy==2.4.6 scipy==1.18.1`. Both commands below also passed with NumPy 2.5.5 and the same SciPy version. Floating-point results can vary with the libraries and platform.

```sh
cd checks
python -B -X utf8 axial_matrix.py
cd replication
python -B -X utf8 run_all.py
cd ../..
```

### Direct matrix tests

[axial_matrix.py](checks/axial_matrix.py) evaluates the predicted optimizer by singular values, samples random inputs with seed `274813` and scans the reduced triangle. The largest absolute residual at the predicted optimizer and the maximum excesses on both sample sets must each be below $2\times10^{-10}$. The reference run printed

```text
p=0.75, a=0.55: F=0.70941425851523, u=0.39714742936167
p=0.9, a=0.55: F=0.69111824392914, u=1.01897934055079
p=0.75, a=0.6: F=0.73329551123294, u=0.00000000000000
p=0.9, a=0.6: F=0.68628421070500, u=0.46079197205166
120 law/order pairs, 2048 random direct trials and 301 x 241 grid points each.
Max absolute residual at the predicted optimizer: 9.99e-16.
Max excess over formula, grid: 1.11e-16, random: -1.08e-13.
```

### Full replication

[run_all.py](checks/replication/run_all.py) sets thread limits before importing the numerical libraries and uses the fixed seeds in the component scripts. The full [reference output](checks/replication/expected.txt) has 263 lines. It begins with `Python 3.12.10, NumPy 2.4.6, SciPy 1.18.1` and ends with `PASS. The log correction is checked on a one-sided estimate, not on exact optima.` The runner checks internal assertions. It does not compare its floating-point output with the file.

The [replication report](checks/replication/report.md) explains the exact endpoint enclosures, 2,704 local optimization starts and the one-sided estimate for larger powers. At $N=2$, $\alpha=.501$, the fixed parity trial fell below the square of the best fitted one-copy value, while a dense two-copy fit rose above it. Neither comparison determines the true optimal gap. The analytic one-copy Bell result in Theorem A.1 concerns the unflagged state.
