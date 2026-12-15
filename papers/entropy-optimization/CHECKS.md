# Finite checks for entropy optimization

## Reproduction

Use Python 3.10 or later with assertions enabled. Omit `-O` and `-OO` and leave `PYTHONOPTIMIZE` unset. The reference output uses CPython 3.12.10. [The single script](check_bounds.py) imports only the standard library modules `fractions`, `itertools` and `math`. It runs offline without input files, TeX or the companion papers.

Run from this paper’s folder.

~~~sh
python -B -W error check_bounds.py
~~~

The linear information inequalities paper has a separate script with the same filename.

## Expected output

The command exits with status 0, writes nothing to standard error and prints these five lines.

~~~text
Transport, arrivals and both denominator identities passed.
Row budget, discounted tails and final D bound passed.
Quadratic selector, tag error and cubic objective passed.
Population counts, witness time bound and tagged objectives passed.
Strict support grid test passed for all 81 rational pairs.
~~~

## Scope

All calculations use exact integers or rational numbers. Each output line reports a different group of assertions.

1. **Entropy coefficients.** The script compares linear forms at all 63 nonempty subset masks of six formal variables. It checks simulation identities for history, transport, arrivals and the lower time bound, along with the classical normalization identity and the two strong-subadditivity terms in the quantum normalization. These comparisons establish algebraic equality. The signs of the individual entropic terms require the hypotheses in the proofs.
2. **Budgets.** Two values per affine variable test the row estimate, recurrences for the proposed discounted sums and the slack in the bound $D=1024(a+1)b$. The simulation estimates also occur in the linear information inequalities paper. Convergence of the tails and applicability of the bounds to arbitrary computations remain analytic steps.
3. **Selection and costs.** A 4 × 4 interpolation grid for the selector and tag indices tests the quadratic selector, the penalty and the cubic objective after clearing denominators. The script separates the generator and error terms, checks all eight sign choices for the three errors and uses both endpoints of the affine reward parameter. These tests rely on the indicated degree bounds.
4. **Population examples.** The backward integer recurrence is checked against multinomial counts and readouts for $(1,k,k^2)$ at $k=1,2,5,12$. The witness time identity uses two values of a formal exponential factor. Two further examples check tagged objectives, including a zero cost and a tag distinct from the objective index. No universal program is executed.
5. **Strict support grid.** The test uses the two-dimensional example with support value $2\sqrt{w_1w_2}$. For each of the 81 points $(a/3,b/3)$, with $1\le a,b\le9$, it sets $N=(a+b)^2+1$ and compares the finite strict-margin test with $ab>9$. This includes boundary points where the strict criterion fails.

The script does not verify the companion theorems, the limiting or computability arguments, or the general section and optimization results. It neither computes nor certifies a noncomputable optimum.
