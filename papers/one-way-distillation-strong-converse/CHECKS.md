# Proof checks and reproduction

## Independent proof checks

Two AI readers worked from a proof-free list of statements. The first also used the hashing and quantum coding theorems. The second assumed the mean-marginal and operational identities when applying the channel estimate. Their arguments supply separate checks of the two main inputs to the converse. The following details let readers compare two alternate derivations with the [paper](one-way-distillation-strong-converse.pdf). The checks are mathematical arguments and finite examples. The work has not undergone peer review or formal verification.

### Discarded mass in Lemma 3.3

The [paper’s proof](src/ensemble.tex) averages a spectral event over a cap of rank-one projections. The first reader obtained the same bound by summing squares of the generators. This checks the estimate on superpositions of weight vectors.

Work on the support of $\sigma$ and order its eigenvalues $s_1\ge\cdots\ge s_d>0$. Take a real Hilbert–Schmidt orthonormal basis $X_\alpha$ of Hermitian matrices containing the diagonal matrix units in this eigenbasis. Extend $X\mapsto D_X$ linearly. By spectral decomposition each $X_\alpha$ is a fixed linear combination of rank-one projections. The fluctuation estimate (3.7) gives $\langle\Xi,\mathcal C_\sigma\Xi\rangle=O(n)$ for

$$
\mathcal C_\sigma=\sum_\alpha (D_{X_\alpha}-m\operatorname{Tr}(\sigma X_\alpha)I)^2
=\mathcal C-2mD_\sigma+m^2\operatorname{Tr}(\sigma^2)I,\qquad
\mathcal C=\sum_\alpha D_{X_\alpha}^2 .
$$

On an irreducible summand of highest weight $\lambda$, the last sum $\mathcal C$ is scalar by invariance under orthogonal basis changes induced by unitary conjugation. Evaluating in a highest weight vector and keeping the diagonal squares gives $\mathcal C\ge\sum_i\lambda_i^2 I$. Also $D_\sigma\le\sum_i s_i\lambda_i I$ there. Indeed, the weights are obtained from the highest weight by lowering steps that move one unit from a smaller index to a larger one. No step increases the dot product with the ordered $s_i$. Consequently

$$
\mathcal C_\sigma\ge \sum_i(\lambda_i-ms_i)^2I .
$$

For $\lambda_d<0$ this is at least $m^2s_d^2I$. Every generator preserves each irreducible summand, including when auxiliary factors are present. The resulting operator bound gives $\|(I-P)\Xi\|^2=O(n/(m^2s_d^2))=o(1)$ at fixed $\sigma$. The estimate allows the constant to depend on the smallest occupied eigenvalue.

### Decoder test in Proposition 6.1

The [paper](src/decoder.tex) uses scalar Jensen. The second reader used interpolation. Write $A$ for the decoder’s pulled-back effect. It satisfies $0\le A\le I$ and $\operatorname{Tr}_R A\le I/M$. For a positive definite density $\beta$ and $p=1/(1-s)$ take $W>0$ with $\operatorname{Tr}W^p=1$. Suppress the reference identity in

$$
h(z)=\operatorname{Tr}\!\left(W^{p(1-z)}\beta^{z/2} A\beta^{z/2}\right).
$$

On $\Re z=0$ the first factor has trace norm one and the remaining product has operator norm at most one. On $\Re z=1$ the first factor is unitary. The remaining product has trace norm $\operatorname{Tr}(\beta^{1/2}A\beta^{1/2})\le1/M$, since imaginary powers on either side preserve trace norm. The function is bounded on the closed strip in finite dimension. The three-lines theorem yields $|h(s)|\le M^{-s}$. At $z=s$ the exponent of $W$ is one. Optimizing over $W$ by Schatten duality, with faithful approximation if necessary, gives

$$
\|\beta^{s/2}A\beta^{s/2}\|_{1/s}\le M^{-s}.
$$

Continuity extends this norm bound to singular $\beta$. A target embedded in a larger output need only satisfy the partial-trace inequality. Equality holds exactly when the adjoint decoder sends the target-span projection to the identity. For an identity channel with the rank-$M$ Bell input, zero weight and identity decoder, the tracial optimizer gives $\mathcal Z_s=M^s$ and $f=M^{-s}\mathcal Z_s=1$.

### Conditions checked in the reduction

Bob keeps the classical index until the hashing step, so the classical entropy terms in the direct sums cancel. For singular $\sigma$, the supporting operator is chosen on its support. There $g\le\ln(d_B)/\lambda_{\min}(\sigma)$, while a finite supporting operator in the original ambient space can fail to exist. In [Lemma 4.2](src/variation.tex), $\|U_i(s)\phi\|<e^{1/4}<2$ makes the two contributions to the conjugation estimate at most $8gLs$ and $4gLs$. In [Proposition 5.2](src/repair.tex) the repair uses $p_i\le\min\{1,(4Ls)^2\}$ before applying $\arccos(1-p_i)\le3\sqrt{p_i}$. Different channels at different sites require a joint optimization in Corollary 6.2.

## Running the finite tests

Run the commands below from this directory. Both scripts use only local data generated in memory. The reference run used CPython 3.12.10 and NumPy 2.5.5. Success means exit code 0 with all the tests below satisfied.

## Exact arithmetic

~~~sh
python -B -W error checks/check_exact.py
~~~

[Source](checks/check_exact.py). The expected output is

~~~text
Branches: mean moment 21025/20736 absolute shift 3451/112500
Three sites: retained 144/625 residual 481/625 residual eigenvalue floor 729/31250
Decoder: Jensen slack 181491136951/1015625000000 target-subspace slack 512/1625
Derivative: coefficient slack at least 56 on L^2 and 176 on gL
Highest-weight cap: checked 13685 rational parameter choices
~~~

All matrix entries here are rational. The program uses standard-library fractions, with no numerical tolerance.

* **Steering and moments, (2.1) and (2.7).** Use $\sigma=\operatorname{diag}(9,16)/25$, the Pauli matrices $X,Z$, and $G=X$. On two copies take the real symmetric Kraus operators $(4I\pm3X\otimes Z)/(5\sqrt2)$. Their squared factors are rational and both outcome probabilities are $1/2$. Although $\sigma$ and $G$ fail to commute, at $s=\ln(9/8)$ one has $e^{sG}=(145I+17X)/144$. The normalized branch moments lie on opposite sides of the product moment and the average agrees exactly.
* **Domination, (3.1).** For $P$ the antisymmetric projector on the first two of three qubits, take $\tau=P\sigma^{\otimes3}P$. The script averages over all six permutations. The averaged projector $\bar P$ satisfies $\bar P^2=\bar P/2$ and commutes with the product. Thus the remainder is at least $\sigma^{\otimes3}/2$ in operator order. The printed floor is $(9/25)^3/2$. This is a finite example of an equivariant projection. It does not simulate the rotation estimator or its asymptotic success probability.
* **Decoder, (6.2).** Map the two input basis vectors to $|0\rangle$ and $(3|1\rangle+4|2\rangle)/5$. Use the Bell target on levels 0 and 1 and $\beta=\operatorname{diag}(1,64)/65$. At $s=1/6$ the script evaluates the sixth trace power by cycling factors. The first slack is $\operatorname{Tr}A(I\otimes\beta)$ minus this power. The second is $1/2-\operatorname{Tr}A(I\otimes\beta)$. Both are strictly positive.
* **Derivative constants, (5.2).** The entropy coefficient is $144$. Using $\sqrt2<3/2$ bounds the weight coefficient $12+8\sqrt2$ by $24$. The program compares both with $200$.
* **Highest weights, Lemma 3.3.** Put $\lambda_d=-k$. The grid uses $2\le d\le8$, $1\le m\le17$, $1\le k\le23$ and $a=j/6$ for $1\le j\le5$. It tests $\min(a,1/d)(m+dk)\le am+k$. This covers only the cap arithmetic. The representation argument and its extension to all input vectors are analytic.

## Noncommuting matrix examples

~~~sh
python -B -W error checks/check_tilt.py
~~~

[Source](checks/check_tilt.py). The reference output is

~~~text
36 two-site trials: marginal error < 1e-10, slope error < 1e-7
Conjugation error < 1e-9, peak strip ratio 0.9984
Peak commutator norm 2.8290, peak real derivative correction 0.0029
48 decoder tests: peak norm ratio 0.9218
96 conditional moment and angle tests passed
~~~

The seed is 20261215. The program uses complex double precision and refuses to run with assertions disabled. Printed maxima are rounded to four decimal places. Linear algebra implementations can differ slightly. The assertions in the script are the acceptance criteria.

**Variation and repair.** The two sites have input dimensions $(2,3)$, output dimensions $(2,3)$ and environment dimensions $(2,2)$. Each trial generates two complex isometries, two Hermitian input weights and a correlated purified input. The three tilt choices cycle through $0.003$, $0.075$ and the common upper endpoint. The script alternates the two optimizing responses until the change in the first marginal is below $10^{-13}$ in Frobenius norm, with a limit of 200 updates. Convergence of this numerical iteration for arbitrary inputs is not used by the proof.

| Comparison | Tolerance or test |
| --- | --- |
| Marginal identities of Lemma 4.1 | Frobenius norm error below $10^{-10}$ |
| Derivative (4.4) | Central difference at step $10^{-5}$ with absolute error below $10^{-7}$ |
| Conjugation in Lemma 4.2 | Matrix identity within $10^{-9}$ in Frobenius norm. The peak commutator exceeds 1 and omitting conjugation changes at least one real derivative by more than $10^{-4}$. |
| Strip estimate (4.8) | Seven arguments per site, ratio at most $1+10^{-9}$. The printed peak excludes the purely imaginary point where the ratio is one. |
| Both signs, local failure and cost change (4.6)–(4.7) | Upper bounds with additive allowance $10^{-10}$ |
| Projection and replacement, §5.2 | Failure probability and output trace within $10^{-10}$, root fidelity lower bound within $2\cdot10^{-7}$, entropy changes within $10^{-7}$, weight change within $10^{-9}$ |
| Final repaired support and derivative bound | Frobenius support residual below $10^{-9}$. Compare the derivative with the repaired objective plus the explicit loss, allowing $10^{-9}$. |

**Decoder.** The 48 tests use target ranks 2 and 3 with a three-dimensional output. They check the partial trace bound, including equality in dimension $M$, and compare the Schatten norm with $M^{-s}$ to $10^{-10}$. The displayed ratio is that norm divided by $M^{-s}$. The separate decoder inequality holds throughout $0<s<1$, so these tests include larger values than the weighted channel estimate permits.

**Conditional entropy.** The 96 tests use states on a $3\times4$ space with varying rank. The positive-spectrum cutoff for the logarithm distribution is $10^{-12}$. Its mass must be within $10^{-9}$ of one. Both exponential moments are checked against $3+10^{-8}$ and the second moment against $(\ln6+2)^2$. The angle inequality permits additive error $2\cdot10^{-6}$.

These checks do not estimate the distillation rate, optimize over all channels or instruments, or verify the asymptotic and uniform arguments. The [paper](one-way-distillation-strong-converse.pdf) supplies those arguments.

## Rebuilding the paper

With a local pdfLaTeX installation and the packages listed in the [README](README.md), run these commands from this directory.

~~~sh
cd src
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
~~~

The expected result is `main.pdf` in the source directory. The reference build produced 15 pages with all cross-references and citations resolved on the last pass. The distributed PDF is named [one-way-distillation-strong-converse.pdf](one-way-distillation-strong-converse.pdf). PDF byte counts and page breaks can vary across TeX installations.
