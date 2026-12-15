# Reproducing the checks

Run all commands from the repository root. Use standard Python 3.12 with NumPy. All data are generated locally. The checks need no network access.

## Manuscript calculations

Run `python -B checks/checks.py`. The fixed seed is 20261215. The expected output is

```text
PASS  Finite phase averages and nonlinear local rule, five parameter choices
PASS  50 complex partial-trace identities and trace-norm bounds
PASS  170 random spectra and exact optimizers, plus near-equality checks
PASS  80 weighted product examples, including two indefinite slots
PASS  Kernel ranks, assisted code witnesses and projection bounds for d = 3, 4, 5
PASS  Spectrum of the rotated Hadamard state, horizon arithmetic through 50
Finite diagnostics only. Universal assertions require the proofs in the paper.
```

## Exact phase averages

Run `python -B checks/phase_edges.py`. This uses the Python standard library only. It enumerates the conditional laws at $(d,m)=(2,4)$ and $(3,3)$, at both ends and the midpoint of the allowed interval for $h$. Exchanging the two states exercises both zero-denominator conventions in Section 2.4. Each pair with nonzero probability is counted once per test. The expected output is

```text
PASS  Exact conditional means and averaged subtraction in 12 cases
Weighted pairs: 4328
Pairs with a zero trace: 824
Maximum exact discrepancy: 0
```

## Independent statement-only replication

Run `python -B checks/replicate.py`. The inputs included 72 exact tests, 2,148 complex tests and 4,898 rank comparisons. Every check passed. The lowest signed residual was $-2.665\times10^{-15}$, at a known equality case. The tolerance was $2\times10^{-11}$.

The reference calculation used CPython 3.12.10, NumPy 2.4.6 and seed 6279541. The script sets common BLAS thread counts to one, runs locally, and requires no data files or external services. It exits successfully with `PASS` or raises an exception with the failing case. The exact rational results should agree across platforms. Floating-point minima, optimization endpoints and counts near the threshold can depend on NumPy and BLAS.

## What was measured

The coefficient matrix has row indices on A and column indices on B, in slot order. Each floating-point input has unit Frobenius norm up to rounding. A margin is the computed expectation minus the claimed lower bound. Homogeneous margins use the original unnormalized product of projections. General product margins use the factors divided by (1-t_i). Rank margins divide the expectation by the measured squared norm and subtract the unit-vector rank bound.

Each local operator subtracts the corresponding weighted partial trace on the diagonal. For the 723 tests with total local dimension at most 12, an independently assembled dense Kronecker product with interleaved indices gave a maximum absolute difference of 9.04e-16. The homogeneous calculation also checked the projection identity by taking the squared norm after application.

All floating-point matrices use complex128. The code recomputes the singular values of the assembled matrix, checks the prescribed positive spectrum and bounds the Frobenius norm of the singular-value tail by 2e-11. Only the prescribed number of nonzero values enters the sum. Signed residuals below -2e-11 fail. Designated equality cases require absolute residual at most 2e-11 and deliberately strict cases must exceed 2e-11. Minima below are signed, without clipping. The last column in the output excludes the entire tolerance interval.

## Instances

- The first 65 homogeneous parameter choices use `d = 2, 3, 4, 5, 8` with respective maximum copy counts `5, 4, 3, 3, 2`. All copy counts from 1 to the maximum and all ranks from 1 through d are included. Four further choices use two copies at d = 11 and ranks 2, 5, 10, 11.
- The 26 normalized product choices are enumerated in `families()`. Eight have no weight above the local threshold, four have one and fourteen have two. The latter group accounts for 291 tests. Examples include dimensions (11, 13) at rank 2 with both weights 1/2 and (2, 4, 5) at rank 3 with all weights 1/3. Other tests include a zero operator weight, all weights zero, weights 1e-12 above local thresholds and four cases in which no slot of maximum weight can host the rank.
- Every parameter choice received six pairs of independent complex orthonormal frames and six corresponding positive matrices. Two additional searches per choice used projected gradient descent on the left and right frames with polar retraction and backtracking. The spectra were fixed to a flat vector and a geometric sequence ending at 0.17, both normalized in Euclidean norm. Each search used up to 80 iterations. Only the final point counts as one test.
- Every eligible maximizing slot was tested with a positive factor, rank-one projectors on other slots and a common phase. For rank at least two the tested spectra included largest-to-smallest ratios of 1, 1/0.17 and 1e8. The 18 off-maximum placements with flat spectra also had their margins checked against `(r-1)(H-h_i)`.
- At rank below d, 208 rotations, 64 relative phase changes and 34 entangled positive examples all had strictly positive homogeneous margins. At rank d, 13 traceless minimizers had an identity factor on one slot and orthogonal left and right vectors on a different slot. Those examples illustrate why the equality characterization is restricted to rank below d.
- Of 102 homogeneous searches at rank below d, 71 reached the margin tolerance. Their largest absolute trace deficit `1 - |tr X| / sum(s)` was 9.23e-11. For each left slot, the impurity was one minus the top eigenvalue of its reduction of `XX* / ||X||_F^2`. The largest absolute sum after omitting the most impure slot was 7.66e-15. These are diagnostics for the proposed structure, without an assumed stability theorem.

## Smallest margins

| Check | Minimum signed margin | Smallest resolved positive margin |
| --- | ---: | ---: |
| Homogeneous spectrum | -8.8818e-16 | 5.6753e-11 |
| Normalized product | -2.6645e-15 | 7.4555e-10 |
| Exact arithmetic | 0 | about 3.0291551882460965e-29 |

The two floating-point minima occurred at constructed equality cases. The homogeneous one had d = 8, n = 2, rank 3 and a spectral ratio of 1e8. The product one had dimensions (2, 7, 8), rank 2, all weights 1/2 and a geometric spectrum on the last slot. The smallest resolved positive margins came from flat-spectrum searches at (d, n, r) = (2, 5, 1) and at dimensions (2, 3, 3, 3), rank 2, with weights (0.2, 1/3, 0.33, 0.32). Among cases with two indefinite factors the smallest resolved margin was 5.3235e-9 at dimensions (3, 5), rank 2, with both weights 1e-12 above their respective local thresholds.

The 4,898 rank comparisons include every cutoff from the input rank through d. At cutoff two the 842 comparisons included 46 constructed minimizers of rank two. The signed minimum at cutoff two was -2.2204e-16. The smallest deliberate rotation margin was 1.2500e-7 and the smallest off-maximum margin was 4.0000e-7.

## Exact checks

The exact calculation uses integer Gram matrices `X = A A^T` and the identity `sum(s) = tr X` for positive matrices. It expands the operator over subsets of slots using squared norms of partial traces and rational coefficients. Division by the squared Frobenius norm occurs only after subtraction. No floating-point quantity enters these 72 comparisons.

The tested homogeneous triples (d, n, r) are (2, 3, 1), (2, 3, 2), (3, 2, 2), (4, 3, 3) and (5, 2, 2). The additional dimensions are (3, 4, 2) at rank 2 with all weights 1/2 and (2, 4, 5) at rank 3 with all weights 1/3. Each eligible host was used. The two host factors in A were the first r columns of the identity, and those columns plus an all-ones matrix. Spectator vectors were (1, ..., d_i). Both constructions gave zero margin. For the second construction, replacing A by `scale * A + E_11` at scales 1 and 10^12 gave strictly positive margins. The smallest occurred at (4, 3, 3) and scale 10^12. Its exact value appears below.

## Expected output for the independent implementation

```text
exact: 36 zero, 36 strict, least positive 8906625000000000000000000000/294030000000000093600000000012620000000000008000000000001
seed 6279541, tolerance 2e-11
problem   sample        count    minimum   within tol    min > tol
product   complex        156   0.0000e+00         6    2.6009e-01
product   off-max         18   4.0000e-07         0    4.0000e-07
product   positive       156   0.0000e+00         6    4.7436e-02
product   search          52  -8.9668e-16        17    7.4555e-10
product   witness        123  -2.6645e-15       123             -
uniform   boundary        13  -9.7145e-17        13             -
uniform   complex        414   8.1712e-02         0    8.1712e-02
uniform   entangled       34   1.0338e-01         0    1.0338e-01
uniform   phase           64   3.0666e-04         0    3.0666e-04
uniform   positive       414  -3.3307e-16       132    9.6296e-02
uniform   rotation       208   1.2500e-07         0    1.2500e-07
uniform   search         138  -6.6613e-16        92    5.6753e-11
uniform   witness        358  -8.8818e-16       358             -
rank bounds: 4898, minimum -3.3307e-16
rank at most two: 842, minimum -2.2204e-16
tight cases: 494, max error 2.6645e-15
dense checks: 723, max error 9.0366e-16
near minima with r < d: 71, max phase defect 9.2296e-11, max spectator defect 7.6605e-15
PASS
```

