# Reproducing the finite checks

Use Python 3.12 and NumPy for the matrix checks. The reference run used CPython 3.12.10 and NumPy 2.4.6. From the repository root run

~~~sh
python -B -W error checks/check_exact.py
python -B -W error checks/check_blocks.py
~~~

The scripts generate their inputs locally. Each reports success by exiting with code 0. They use explicit exceptions so that Python assertion settings do not affect the checks. The reference outputs are [exact.txt](checks/exact.txt) and [blocks.txt](checks/blocks.txt).

## Exact arithmetic

[check_exact.py](checks/check_exact.py) uses the standard library. It orders the input by the first sender’s bit and then the four payload and two active labels. The unnormalized Choi matrix uses the input index first. Multiplying the noiseless matrix by 401 allows each entry to be stored as a pair of integers. The program builds it as a sum of four outer products with positive weights and checks the output partial trace entrywise for each noise level. The noisy matrix adds a positive scalar times the identity to a positive semidefinite matrix. The lower bound follows from that scalar.

Repeated squaring gives the real part of $(20+i)^{32}$ exactly. The strict cosine bound is checked by integer comparison with $401^{16}$. The script uses rational arithmetic for the probability of at least one replacement in sixteen positions, the lower bound after dropping the binary flag, the contraction coefficient bound and the single-site comparison. These calculations use the analytic entropy inequalities in [Lemma 2.3](src/active.tex) and [Appendix A](src/contraction.tex).

For the covariance identity, enumerate all 286 distributions on the two tag bits with masses in tenths. At each of the two noise levels use all 25 pairs of inactive first-group probabilities from the grid $0,1/4,1/2,3/4,1$. Compare the exact covariance computed by conditional independence with the expression in [Proposition 3.3](src/cost.tex). Check the complement estimate for all cases and the lower bound on the prefactor whenever both probabilities are at most $3/4$.

Expected standard output

```text
Choi partial trace: 144 entries per channel, exact
Positive Choi lower bound: 2^-42 times I_48
Re((20+i)^32) = -12457391190494371373909503487110534598399
16 |Re((20+i)^32)| < 401^16: passed
Witness length 16: F > 9/10, L <= 31, both noise levels
9/310 > 11/[401(1-46 eta)]: passed
Exact two-tag covariance comparisons: 14300
```

## Matrix calculations and placement sums

[check_blocks.py](checks/check_blocks.py) uses NumPy, seed 90521, and one thread for the common BLAS backends. The absolute tolerance is $3\times10^{-11}$ for the entropy and matrix comparisons. Small negative eigenvalues down to $-10^{-12}$ are allowed as roundoff in the entropy evaluations and omitted from the sum. The noise strength $2^{-40}$ is small relative to the absolute tolerance. These tests check consistency of the formulas. The positive-definiteness and strict information margins rely on exact bounds.

- **Diagonal reduction.** At each of lengths one and two and each noise level, draw four independent pairs of complex purification matrices with reference dimensions two and three. Build the joint output by summing projectors for each measured bit word and tag set. Apply the noise by partial trace and replacement. Compare $f$ and $s$ with the corresponding quantities after dephasing the two input densities.
- **Block formulas.** On diagonal inputs, contract the conditional output and second reference including all inactive symbols. Compare its entropy to the output entropy of a separate Weyl complementary channel. The active-only calculation constructs phases from the bit words. Check the information upper bound, the flip inequalities, and $\Delta-L\ge\sum_i p_i^2/12+2^{-13}(p_{12}-p_1p_2)^2$ at length two. At length one omit the pair term and compare both information values to a full direct contraction. Three product cases at every length and noise level test equality for independent payloads. These include the uniform all-payload endpoint and the all-active case.
- **Placement sums.** Use two identical unbiased active bits and group sizes $h=1,2,3,4$ at both noise levels. Set $k=2h$, $p=1/(32k^2)$ and $u=(1-p)/(2-p)$. This choice of $u$ is in the required interval for the output-divergence estimate. The script does not optimize $u$ for the noisy case. Enumerate all $4^k$ output words and all $h^2$ placements. Check orthogonality for distinct placements, the linear-term identity, and the divergence bound via chi-squared divergence in [Lemma 4.1](src/spread.tex).

Expected standard output

```text
Direct off-diagonal comparisons: 16
Conditional product inputs: 12
Uniform all-payload endpoints: 4
Two-bit placement laws: 8, group sizes 1 to 4
All finite matrix checks passed.
```

The scripts do not compute the unrestricted pattern supremum or decide whether a finite pattern attains it. The two cases in [Section 5](src/gap.tex) address those possibilities analytically.
