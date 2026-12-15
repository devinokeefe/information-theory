# Multiplicativity of Schatten product tests for positive semidefinite operators and multipartite Petz information

[Read the paper](positive-tensor-products.pdf) · [LaTeX](src/main.tex) · [Prior work by result](PRIOR_ART.md) · [Checks and expected output](CHECKS.md)

## Abstract

Each of several laboratories chooses a matrix of Schatten norm at most one. We maximize the trace pairing of their tensor product with a positive semidefinite operator. For independent inputs, each laboratory may test all its factors jointly. The maximum is exactly the product of the separate maxima whenever every local exponent is at least two. The exponents may differ between laboratories. This implies additivity of fully minimized multipartite Petz Rényi information for orders from one half up to, but excluding, one. One pure state of three qutrits violates additivity at every positive order below one half. The proof of multiplicativity combines a selection argument for quantum marginals with a norm bound for two copies of a test that share some of their systems.

## Main results

Let $s$ be a fixed finite number of laboratories and $2\le p_i\le\infty$. On finite-dimensional complex Hilbert spaces set

$$
m_{\mathbf p}(X)=\max_{A_i\ge0,\ \|A_i\|_{p_i}\le1}
   \operatorname{Tr}\!\left[X\bigotimes_{i=1}^s A_i\right].
$$

**[Theorem 1.1](src/main.tex)** assumes that $X$ is positive semidefinite on the full tensor product. The Schatten norms use ordinary trace. For any finite list of such operators, the symbol $\boxtimes$ groups together corresponding laboratories. Then

$$
m_{\mathbf p}(X_1\boxtimes\cdots\boxtimes X_r)
=\prod_{j=1}^r m_{\mathbf p}(X_j).
$$

The local dimensions can vary between inputs. Each $p_i$ stays fixed across the list. One can use complex tests and maximize the modulus with the same answer. A laboratory at exponent $\infty$ can be traced out.

**[Corollary 1.2](src/main.tex)** applies the theorem to $X=\rho^\alpha$ with every $p_i=(1-\alpha)^{-1}$. For $1/2\le\alpha<1$, define

$$
I_\alpha(\rho)=\inf_{\sigma_1,\ldots,\sigma_s}
 D_\alpha^{\mathrm P}\!\left(\rho\middle\|\bigotimes_i\sigma_i\right),
\qquad
D_\alpha^{\mathrm P}(\rho\|\xi)=
\frac{\log\operatorname{Tr}(\rho^\alpha\xi^{1-\alpha})}{\alpha-1}.
$$

Each $\sigma_i$ is a density matrix and zero overlap gives divergence $+\infty$. Then $I_\alpha(\rho_1\boxtimes\cdots\boxtimes\rho_r)=\sum_j I_\alpha(\rho_j)$ even when the comparator at each laboratory allows arbitrary correlations among that laboratory’s factors. The paper uses natural logarithms.

**[Proposition 6.1](src/sharpness.tex)** shows that the exponent threshold is sharp. Let $X$ project onto the normalized determinant of three qutrits. Extend the definition of the product test to $1\le p_i\le2$ and put $\theta=2/\min_i p_i-1$. Then

$$
m_{\mathbf p}(X)\le (1/6)^\theta(1/\sqrt{27})^{1-\theta},
\qquad
m_{\mathbf p}(X\boxtimes X)=1/27.
$$

The ratio of the grouped value to the square of the single value is at least $(4/3)^\theta$. It exceeds one even if only one exponent is below two. The one-copy bound is exact when the smallest exponent is one or two. We make no claim of equality in this bound at intermediate exponents. Taking $p_i=(1-\alpha)^{-1}$ gives $I_\alpha(X\boxtimes X)<2I_\alpha(X)$ for every $0<\alpha<1/2$ using the same definition of the divergence. Extra one-dimensional laboratories preserve the example.

Burri’s [doctoral thesis, §3.5.2, p. 72](https://www.research-collection.ethz.ch/server/api/core/bitstreams/5eb8776c-f5bf-4c85-a054-df866f982831/content#page=83) asks which bipartite properties extend to this multipartite quantity. Corollary 1.2 addresses additivity for $1/2\le\alpha<1$. [Section 2](src/context.tex) credits Devetak, Junge, King and Ruskai for two laboratories. The deduction of multiplicativity for $\sum_i1/p_i\le1$ uses Hansen’s joint concavity theorem. The main case requiring the argument here has at least three finite exponents and $\sum_i1/p_i>1$. For the Petz application this means $1/2\le\alpha<1-1/s$. The [prior-work comparison](PRIOR_ART.md) distinguishes the sandwiched divergence, classical product alternatives and nested Schatten norms.

## Claims and evidence

AI systems developed the arguments, manuscript and checks in a collaborative research session. Separate AI readers examined the proof and reconstructed the argument from definitions and statements of the result and intermediate claims. These were same-model checks. A further AI reader assessed possible reductions to completely bounded norms from the theorem statement. The example at the end of §2 shows why optimizing over a merged pair of laboratories can give a strictly larger norm at every bipartition. The work has not undergone journal peer review or formal proof verification.

**Outside review reported by the project owner.** The reviewer reported finding no error after independently re-deriving the steps. The reviewer could not derive the result from completely bounded norm multiplicativity. The reviewer identified the nested limits in Lemma 3.1 as the main point of concern and checked them by hand. The revised proof gives finite bounds at every possible stopping step and specifies the order of all precision choices and cutoffs.

The report describes about 8,700 grouped searches with three or four laboratories, qubits and qutrits, two or three inputs and various exponents, including inputs of the form $\tau^\alpha$. It reports no counterexample in the theorem’s range and agreement with upper bounds from a positive partial transpose relaxation on about 124 pairs at $(2,2,2)$. The reviewer also reports saturation of the local bound in Lemma 4.2 at or above two and violations at $1.8$ and $1.5$.

Below two, the reported control ratios were about $1.248$ for the two-qutrit antisymmetric projector at $p=1.05$, and about $1.333$ for the three-qutrit determinant at sampled $p\le1.6$, $1.189$ at $p=1.9$ and $1$ at $p=2$. These are observations from the outside report. Its runs are separate from the reproducible checks below. Proposition 6.1 gives an analytic certificate independent of those searches.

| Claim | Mathematical basis | Reproducible evidence and limits |
| --- | --- | --- |
| [Theorem 1.1](src/main.tex) | [Proposition 5.1 and the exact growth argument](src/words.tex) | Eight exact integer certificates bound individual three-qubit inputs at exponent two. In 72 joint searches the largest observed ratio to the product of those upper bounds was 0.99999996. No joint optimum was certified. |
| [Lemma 2.1](src/context.tex) | Polar decomposition, positive trace pairing and equality in Schatten duality | Twenty product examples test the coordinate functional at mixed exponents, including complex replacements. |
| [Lemmas 3.1 and 3.2](src/selection.tex) | One measurement for many sites, outcome reduction and selection at an adaptive scale | Thirty-two states and 864 individual outcome comparisons test covariance and compression. The growing size of the selected set and both sublinear estimates rely on the proof. |
| [Lemmas 4.1 and 4.2](src/interpolation.tex) | Logarithmic comparison on supports and interpolation between operator and Hilbert–Schmidt norms | Twenty ensembles of test tuples exercise the logarithmic bound. The maximally entangled example checks the local threshold on both sides of two. |
| [Proposition 5.1](src/words.tex) | A derivative at the strip boundary and two disjoint copies of the complementary system | Sixty three-laboratory calculations test the order of noncommuting factors, support identities and recombination of the two traces. Thirty have a singular selected marginal in the first laboratory. |
| [Corollary 1.2](src/main.tex) | Trace maximization for a negative prefactor and the power substitution | Twelve fixed-reference comparisons at four orders check regrouping and the power substitution. The optimized equality follows from Theorem 1.1. |
| [Proposition 6.1](src/sharpness.tex) | Determinant expansion, two endpoint estimates, scalar Hölder and Theorem 1.1 at exponent two | Exact arithmetic checks all 243 matrix-unit coefficients and evaluates the endpoint and grouped witnesses. The upper bounds rely on the proof. |

## Reproduce

The four scripts run offline from this directory. The reference run used CPython 3.12.10 and NumPy 2.5.5. The sharpness check uses only the Python standard library. See [CHECKS.md](CHECKS.md) for the exact arithmetic, sampling, tolerances and expected output.

~~~sh
python -B -W error checks/check_pairs.py
python -B -W error checks/check_measurement.py
python -B -W error checks/check_strip.py
python -B -W error checks/check_sharpness.py
~~~

To rebuild the paper, use pdfLaTeX with the AMS classes, Latin Modern, mathtools, needspace, geometry, xcolor, microtype, hyperref and bookmark. The bibliography is included. From this directory run

~~~sh
cd src
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
~~~

The rebuilt paper is main.pdf in the source directory.

