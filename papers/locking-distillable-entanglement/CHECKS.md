# Reproducing the finite checks

Run each command from the directory containing this file with Python 3.11 or later, assertions enabled and NumPy installed. The recorded runs used CPython 3.12.10 and NumPy 2.4.6. The scripts run offline and create no files. Each should exit with status zero, write nothing to standard error and print the lines shown below.

## Posterior comparison, coupling and decoding

```sh
python -B -W error checks/posterior.py
```

```text
246 rational posterior comparisons and 738 derivative checks
All 8 subsets checked for the three-step capped coupling
27 prefix counts and 915 scalar decoding bounds checked
Negative controls detected each omitted posterior term and an uncapped atom
PASS (integer and rational arithmetic)
```

The first script checks the same comparison as Lemma 6.1 by a separate derivative argument. It uses all 80 nonzero two-by-two tables with entries in $\{0,1,2\}$, normalized to probabilities, with three choices of cap and comparison weights. Six more tables use two or three coordinates with four symbols each. They include point masses and laws concentrated on a diagonal. The weights $b_i(k_{-i})$ include zero and values above one. The small examples use $r=2$, $p=4$, $C=2$ and $\Lambda=1$ or $2$. They test the finite comparison with the parameters varied independently.

Put $A=2d^{1-p}$ and let $E_J$ denote averaging over the indicated coordinates with the other labels fixed. For the probability table $p_0$ the test uses $W=A^g(1+M^g p_0)/2$. It checks every section bound $E_J W\le A^{|J|}$. Define

$$
Z_t=\sum_J t^{|J|}E_J W,\qquad
h_i=\sum_k\big(p_0(k)-\Lambda b_i(k_{-i})/M\big)_+
      +(\Lambda/C)\sum_{k_{-i}}b_i(k_{-i}).
$$

For $t=1/3,2,1/A$ the script splits $Z_t=R_i+t E_iR_i$, where $R_i$ keeps the subsets omitting $i$. It verifies the logarithmic derivative identity and its lower bound

$$
\mathbb E_{p_0}\frac{t Z_t'}{Z_t}
=\sum_i\mathbb E_{p_0}\frac{t E_iR_i}{R_i+t E_iR_i}
\ge\frac{t}{C+t}\sum_i(1-h_i)_+ .
$$

Both the integrated inequality $\mathbb E_{p_0}\log_2 W\le g-\log_2(1+1/(AC))\sum_i(1-h_i)_+$ and the resulting bound on $\mathbb E_{p_0}[gr+(\log_2 W)/p]$ are checked by exponentiating and clearing denominators. Separate one-coordinate tests with $r=2$, $b=1$, $p=16$, $M=2^{29}$ use a point mass for both $p_0$ and $W$. Taking the comparison weight zero or $M/\Lambda$ shows why both terms in $h_i$ matter.

In the paper the clipped mass is retained. As an alternative check, the coupling test completes each clipped four-symbol distribution to a probability law capped at $1/2$. It checks the two marginals and the mismatch mass, then computes the full three-step law with the next distribution chosen from the past true outcomes. For every subset $I$ it checks each atom of the capped marginal against $2^{-|I|}$.

For $1\le r\le6$ the script enumerates the nonidentity Pauli errors of an isotropic state. Testing $u$ positions accepts $2^{2r-u}-1$ errors, including $2^u-1$ with no residual error. For $r=2^{10},2^{12},2^{16}$ it checks all $0\le j\le24\log_2 r$ with $u=30\log_2 r$, $\theta=r^{-4}$ and clean mass at least $f=(1-\theta)2^{-j}$. The conditional error is bounded by $2^{-u}/f\le2r^{-6}$. Using $h_2(x)\le x\log_2(\mathrm e/x)$ gives a scalar hashing lower bound of at least $(r-u-1)2^{-j}$ per input. A separate check without a prefix at $j=0$ bounds the loss by $3/r^3$.

## Mask subsets, compressed operators and Haar moments

```sh
python -B -W error checks/moments.py
```

```text
540 mask list bounds over 15 erasure patterns
480 Clifford projectors, 3 compressed covariance tests and 36 Parseval tests
Exact Haar coefficient bounds checked at orders 2, 3 and 4
Negative controls detected missing overlaps, premature compression and too small e
PASS (exact Haar coefficients and absolute tolerance 2e-11 elsewhere)
```

The mask test uses eight complex bases in dimension $M=8$ and every erasure pattern on the first $2^t$ bases for $0\le t\le3$. It builds the flag states with the remaining classical bits and checks $\sum_k\rho_k=M I_F/\dim F$. For every one- or two-element list $S$ it bounds the top eigenvalue of $(\dim F/M)\sum_{k\in S}\rho_k$ by $2^{-j}+(1-2^{-j})\delta$. Here $\delta$ is the largest norm of a pairwise overlap compressed to $S$ within a retained block. The same calculation checks the clipped posterior mass for a sample effect. Omitting the overlap term fails.

For $d=e=2$ the 480 choices of two signed anticommuting Pauli generators on Bob give the Clifford orbit of the Bell subsystem projector. The script checks the covariance of each Alice block of $H=(4P-I)/\sqrt3$ on the traceless matrix space. For two independent coordinates it computes the mean squared Hilbert–Schmidt norm after compression to three Bob subspaces of ranks 1, 2 and 4. One calculation uses the tensor covariance. The other uses Pauli orthogonality on Alice and enumerates all 225 pairs of nonidentity Bob Paulis.

For 12 label pairs on each subspace the script selects a state by diagonalizing a combination of the compressed operators. If $w$ is the law of the two binary tests and $\mu$ the product Bernoulli law of parameter $1/4$, the identity tested is

$$
\sum_x w(x)^2/\mu(x)=1+|\langle H_1\rangle|^2+
|\langle H_2\rangle|^2+|\langle H_1H_2\rangle|^2 .
$$

The product is formed on the full space before compression. Multiplying the two compressed operators instead changes the result.

For orders $p=2,3,4$, $d=2$ and $e=64$, rational elimination solves the permutation Gram system for the Haar average of the cyclic shift on the $d$ factors. The coefficient one-norm is below $2d^{1-p}$. At $p=3$ and $e=2$ the sum of coefficients is $7/10$, exceeding the target $1/2$. This last value is the eigenvalue on a symmetric tensor.

## Two-copy switches, likelihood and communication

```sh
python -B -W error checks/switches.py
```

```text
4 decoding patterns and 1024 conditional product outcomes checked
9216 likelihood cells and the public transcript inequality checked
Two caps checked for all oriented switch comparisons and pure refinements
Negative controls detected omitted transposes and changing the order of clipping
PASS (absolute tolerance 2e-11, negative-control gap above 1e-6)
```

These toy states use $M=d=e=2$, $\theta=1/16$ and four complex mask choices. For every erasure pattern the script averages the fidelity obtained by guessing the missing bits, measuring the flag and undoing the estimated payload rotation. It checks the lower bound $(1-\theta)2^{-j}$ and the exact fidelity when every bit is present.

For the two-copy calculation one of the two mask bits remains in a four-dimensional flag. Alice measures both local letters together in a Bell basis and announces one bit $T$. Bob chooses one of two joint bases according to that bit. The remaining local outcomes are $X,Y$. For each letter there are three preparation choices, comprising the tracial input or one of two active labels. The script compares direct Born probabilities for all nine combinations with the formula using the transpose of Bob's reduced output. It checks the largest-eigenvalue likelihood bound against the reference law with tracial payloads. After averaging over labels, the reference is uniform for every switch pattern. Relative entropy before and after dropping the hidden data bounds $I(X:Y\mid T)$.

In each direction the other letter is refined into pure states and contracted against the product measurement ket. The script checks the resulting Schmidt rank, the tracial weights, and the probabilities after inserting an active label. Conjugating the contraction and transposing the whole testing operator gives the same probabilities. For caps 1 and 2 the script checks the one-sided excess against one minus the clipped mass, the direction of the inequality under averaging and the pattern reweighting factor $(1-\theta)/\theta$. Some cells change if a transpose is omitted. Clipping before and after averaging gives strictly different totals in the examples.

## Random subsets, projection words and Bell labels

```sh
python -B -W error checks/charges.py
```

```text
Random subset rule: 510 exact laws
Projection products: 9 Gaussian matchings
Centered transpose: 746 matchings, 471 with singletons
First-error stopping rule: 5460 Bell labels
PASS (exact)
```

This is the direct random-subset proof in Lemma 6.1. The script enumerates all 255 nonempty supports on three binary sites using both uniform and index-weighted masses. It checks the joint domination and the bound on the sum of the conditional inclusion probabilities over a single coordinate. For each choice of subset it computes the corresponding weighted moment and its upper bound. The exponential comparison is tested before Jensen's inequality.

The word test uses the four standard basis vectors and four normalized Walsh vectors in dimension four. For each Gaussian matching at moment orders one to three it averages the cyclic product trace of the associated rank-one projections over all assignments of independent symbols, including coincidences. It checks the absolute trace bound used in Lemma 9.2. The centered test uses the four two-qubit Bell projectors. In the Bell basis the centered partial transposes multiplied by four have diagonal entries that permute $(-3,1,1,1)$. The test checks all pairings at lengths two, four and six for the zero from singleton cycles and the label-count bound of Lemma 9.3. The last test enumerates the first nonzero error position at one to six Bell pairs and checks the conditional mean estimate used in Lemma 8.1.

## Scope

These checks concern finite identities, examples and scalar estimates. The small matrices need not satisfy the large-dimension hypotheses simultaneously. The scripts do not construct the large ensembles or simulate asymptotic distillation. Uniformity over all input subspaces, copy counts, interactive protocols and erasure patterns requires the mathematical arguments in the paper.


