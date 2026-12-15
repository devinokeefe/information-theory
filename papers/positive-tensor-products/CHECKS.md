# Reproducing the checks

Run from this directory with Python 3.12 and NumPy. The reference environment used CPython 3.12.10 and NumPy 2.5.5. Each command runs offline, generates its own inputs and exits with code 0 on success. The three scripts using NumPy set common BLAS thread counts to one before importing it. The sharpness check uses only the standard library. All four raise exceptions for failed tests even when Python assertions are disabled.

~~~sh
python -B -W error checks/check_pairs.py
python -B -W error checks/check_measurement.py
python -B -W error checks/check_strip.py
python -B -W error checks/check_sharpness.py
~~~

The certificate arithmetic in the first script and all arithmetic in the fourth are exact. Optimization, spectral decompositions and the second and third scripts use floating-point arithmetic. Last digits of local search values can vary across numerical libraries.

## Single-factor bounds and grouped searches

[check_pairs.py](checks/check_pairs.py) generates eight three-qubit matrices $X=GG^*/L$ with Gaussian integer $G$ and $L=\operatorname{Tr}(GG^*)$. Seed 70307 generates six matrices with column counts $1,1,2,3,5,9$ and two further examples with large entries on the GHZ and W supports. The eight pairs $(L,U)$ used for the bounds are fixed in the script. The single-factor bound verified in each case is

$$
m_{(2,2,2)}(X)\le\frac{U}{V L\sqrt8},\qquad V=10^8.
$$

Write $P=(I,X_{\rm Pauli},Y_{\rm Pauli},Z_{\rm Pauli})$. The script computes all 64 integer coordinates $T_{ijk}=\operatorname{Tr}[GG^*(P_i\otimes P_j\otimes P_k)]$ using pairs of integers for the complex entries. In the orthonormal basis $P_i/\sqrt2$, a positive first test of Hilbert–Schmidt norm one has coordinates $(1,r)/\sqrt{1+\|r\|_2^2}$ for $\|r\|_2\le1$. Dropping the positivity constraints on the other two Hermitian tests bounds the trace by

$$
\frac{\|T_0+\sum_{j=1}^3 r_jT_j\|_{\rm op}}
 {L\sqrt8\sqrt{1+\|r\|_2^2}},
\qquad (T_i)_{jk}=T_{ijk}.
$$

Cover the unit ball by dyadic cubes. On a cube with center $a/N$ and half-side $1/N$, the tangent plane to $\sqrt{1+\|r\|_2^2}$ at the center has value $(1+(a/N)\cdot r)/\sqrt{1+\|a/N\|_2^2}$. This lower bound is positive on the cube since each nonzero integer center coordinate $a_j$ has magnitude at least one. Convexity of the operator norm reduces comparison with $U/V$ times this affine lower bound to the vertices. At a vertex $b/N$ set $W=NT_0+\sum_j b_j T_j$. The strict test is positive definiteness of

$$
 U^2(N^2+a\cdot b)^2 I_4 - V^2(N^2+a\cdot a)W^{\mathsf T}W.
$$

The program uses arbitrary-precision integers and Schur complements scaled by positive pivots. A failed vertex triggers subdivision into eight smaller cubes. A cube disjoint from the ball is discarded by exact squared-distance comparison. Both subdivision limits raise an exception if reached with work unfinished.

For each unordered pair with repetition the second factor is used once directly and once after complex conjugation. Conjugating all local tests shows that the individual bound also applies to the conjugate. With seed 881, cyclic optimization first uses 25 starts per single factor, at most 350 sweeps and relative stopping tolerance $10^{-15}$. A grouped run uses the separate solution, a Bell projector in each laboratory, the normalized identity and 16 random starts. It allows up to 300 sweeps with relative tolerance $10^{-14}$. Updates contract the other two laboratories and normalize the positive functional to Hilbert–Schmidt norm one.

A direct matrix construction and a separate construction with paired row and column indices must agree within $10^{-15}$ entrywise. After projecting the returned matrices to the positive cone and normalizing, direct trace values must agree with the search objective within $2\times10^{-11}$. The script flags a grouped witness ratio above $1+10^{-10}$. It provides upper certificates for the individual factors only. A local search may miss a better grouped test.

Expected standard output

```text
Exact single-factor bounds verified: 8
Cubes visited: 10920, vertices tested: 76543
Grouped searches: 72, 19 starts per search
Largest witness / product of individual bounds: 0.99999996
```

## The common measurement

[check_measurement.py](checks/check_measurement.py) tests [Lemma 3.2](src/selection.tex) with seed 310493. Thirty purifications include exact rank loss, small nonzero eigenvalues and weak correlations. The other examples are a flag recorded in a rotated basis and a three-qutrit alternating state. Small sites have dimension two or three. The measured reference has dimension two through five.

The script forms the complete product of the local measurements from the proof and uses it to construct the pretty good measurement on the reference. It checks the reconstruction inequality, the covariance identity (3.5), its trace-norm lower bound and the per-site information inequality before compression. It adds the reference kernel projection to one effect. During reduction, the real Hermitian coordinates of an effect and one information coordinate form a vector in dimension $D_0^2+1$. At each step the script finds dependencies by singular value decomposition on disjoint batches of $D_0^2+2$ vectors and rescales until at least one coefficient per batch vanishes. It then recomputes the aggregate information from the surviving effects.

The absolute tolerance is $2\times10^{-9}$ for identities and inequalities, using Frobenius norm on matrix differences. Eigenvalues at most $10^{-11}$ are omitted when inverting the reference on its support. Outcome probabilities at most $10^{-13}$ are omitted from the information sum. Negative eigenvalues from roundoff are clipped in entropy evaluation. These checks address the finite measurement calculation. The asymptotic choice of scale in Lemma 3.1 is analytic.

Expected standard output

```text
States: 32, sites: 96, site outcomes: 864
Largest initial measurement: 3375 outcomes
Each compressed measurement has at most dim(R)^2 + 1 outcomes.
Covariance, information and compression checks passed.
```

## Strip estimates and Petz substitution

[check_strip.py](checks/check_strip.py) uses seed 5783672. A scalar or matrix residual must be less than $2\times10^{-9}$ times the larger of one and the norm of the expected value. Matrix differences use Frobenius norm. For an upper bound the residual is the positive part of the excess. Spectral functions use eigenvalues greater than $10^{-12}$.

- **Boundary identities.** Each of 60 trials has three laboratories and two qubit positions per laboratory. The first exponent is two. The other two are sampled in $[2.01,5]$ and $[2.01,6]$. The first selected marginal has rank one in 30 trials. The calculation tests the support at zero, a local centered derivative with step $10^{-5}$, the norms at the two edges, the ordered cancellation just before (5.5) and the explicit three-position trace in (5.6). These are local and algebraic identities on general tests. The trials do not assume those tests maximize a word. Reversing the two powers in (5.3) must produce an error above $10^{-5}$ in at least one trial.
- **Local threshold.** The maximally entangled projector of dimension three gives the value $3^{2/p-1}$ in the local overlap formula, as explained in Remark 4.3. The script checks $p=1,1.5,1.9999,2,2.0001,3,16$. This local calculation alone would not imply failure of multiplicativity below two. Proposition 6.1 gives a separate example.
- **Logarithmic comparison and optimizer.** Twenty tuples with exponents $(2,2.5,4)$ use three-component ensembles of weights $(0.2,0.3,0.5)$ in each laboratory. Each comparison state is a product on two qubits. The program checks (4.1), then uses the explicit optimizing test for a product coefficient to check (2.1) on complex replacements.
- **Petz identity.** For each order $0.5,0.6,0.75,0.875$, the three examples use input ranks $(1,8),(3,6),(8,1)$. The tests built from the reference states must have local norm one. The trace after grouping is compared with the product of separate overlaps on the logarithmic divergence scale. References are fixed for this test. Corollary 1.2 treats the full minimization.

Expected standard output

```text
Strip identities: 60 three-laboratory examples
First laboratory has a singular selected marginal in 30 examples.
Reversing the noncommuting factors breaks the cancellation as expected.
Local overlap at dimension 3: 7 exponents, including 3 below 2
Logarithm and coordinate-functional checks: 20 product examples
Fixed-reference Petz comparisons: 12
All strip and substitution checks passed.
```

## Three-qutrit sharpness

[check_sharpness.py](checks/check_sharpness.py) checks the determinant expansion in [Proposition 6.1](src/sharpness.tex) over all $3\cdot9\cdot9=243$ choices of a diagonal matrix unit for the first test and arbitrary matrix units for the other two. It forms the integer coefficients of $\sqrt6 D$ from permutation signs, and uses rational arithmetic to evaluate the orthogonal projections and the squared value for three normalized identities. It then groups the six indices of two copies by laboratory and contracts them with the three unnormalized Bell vectors. Squaring and dividing by $6^2\cdot3^3$ gives the grouped projection value. The script also checks that this value divided by the square of the orthogonal-projection value is $4/3$.

The estimates for arbitrary tests, including the strict one-copy upper bound relative to $1/\sqrt{27}$ for exponents below two, follow from the proof. The script checks the expansion and witnesses. Its outputs do not estimate an interior optimum.

Expected standard output

```text
Determinant expansion: 243 matrix-unit coefficients
Orthogonal projections: 1/6
Squared normalized-identity value: 1/27
Grouped Bell projection value: 1/27
```
