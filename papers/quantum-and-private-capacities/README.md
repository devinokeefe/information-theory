# The quantum and private capacities of finite channels have uncomputable directional derivatives

[Read the paper](quantum-and-private-capacities.pdf) · [LaTeX source](src/main.tex) · [Prior work by result](PRIOR_ART.md) · [Tests and expected output](CHECKS.md)

## Abstract

For ordinary quantum capacity and private classical capacity we give two line segments of memoryless channels in fixed finite dimensions. Both endpoints of each segment have real dyadic Choi matrices. Each capacity starts at a rational value, and the two right derivatives agree. Their common value has the Turing degree of the halting problem. At any finite blocklength the derivative of the corresponding optimized rate per use is a permutation test optimum on exactly that many points. The secants converge to these slopes uniformly in blocklength. The proof supplies no rate for that limit. On a fixed sequence of channels, every computable blocklength cutoff misses the stated shrinking tolerance infinitely often. A separate reduction shows that even with the exact rational capacity supplied, deciding finite attainment is undecidable in varying dimensions.

## Main results

Let $L$ be quantum capacity $Q$ or private classical capacity $P$. For $h$ uses let $l_h$ be the optimized coherent or private information divided by $h$, respectively. Arbitrary entanglement across inputs is allowed. The private optimization permits mixed letters, with the full complementary output available to the eavesdropper. In both cases $L=\sup_h l_h$. There is no feedback, side channel or preshared entanglement.

**Endpoint derivative.** [Theorem 1.1](src/intro.tex) constructs a separate family for each capacity. With $a=L(N_0)$ rational, the conclusion is

$$
N_u=(1-4u)N_0+4uN_{1/4},\qquad
\frac{L(N_u)-a}{u}\ge v,\qquad L(N_u)=a+uv+o(u)
\quad (0<u\le 1/4).
$$

The number $v$ is the supremum of the mean score of one fixed test over finite permutation actions. The expansion is as $u$ tends to zero from the right. For each $h$, [Theorem 13.1](src/slopes.tex) bounds the secant of $l_h$ below by $v_h$, the maximum on exactly $h$ points. Its excess over $v_h$ tends to zero uniformly in $h$.

The construction is specified algorithmically in the text. The scripts check finite parts of it. **No script builds the complete channel matrices.**

**Uniform approximation.** On the sequence $u=2^{-j}$, $j\ge2$, the oracle takes both $j$ and a desired precision $k$ and may return any rational within $2^{-k}$ of the capacity. Every such oracle computes the halting problem, and a halting oracle can supply the approximations. The reason is that secants bound $v$ from above while enumerating finite actions bounds it from below. This argument leaves the degree of each individual capacity on the sequence unspecified.

[Corollary 1.2 and §14](src/finish.tex) extend this degree statement to positive definite real dyadic Choi matrices in fixed dimensions. The positive definite examples lie on a quadratic perturbation of the line for $0<u\le 1/8$. In varying dimensions fixed-error hardness was already known. [Xiao](https://arxiv.org/abs/2612.19998v1) gives it for $Q$ on positive definite complex rational data and [Wang](https://hexagonmath.org/pdf/2612.02176v1) for $Q,P,C$ on real rational data. Here the combination of positive definiteness and real dyadic entries also covers $P$. Wang’s §III uses the same subgroup-test results. Appendix A combines all the tests into a single Boolean test to keep the dimensions fixed.

**Blocklength.** Let $M_j$ denote the channel at $u=2^{-j}$ on the line or its positive definite perturbation. By [§14](src/finish.tex), for every total computable function $f$ taking positive integer values, the following inequality holds for infinitely many $j$

$$
L(M_j)-\max_{1\le h\le f(j)}l_h(M_j)>2^{-j}/j.
$$

[Cubitt et al.](https://doi.org/10.1038/ncomms7739) and [Elkouss and Strelchuk](https://arxiv.org/abs/1502.05326v1) give arbitrarily long delays. For each cutoff $k$, [Mergen’s draft, Theorem 3](https://raw.githubusercontent.com/gokhanmergen/agentic-information-theory/50cc9bcea0126b9596af9519211b3c5b0f1ecfb9/paper/qubit-capacity-unbounded-horizon/main.pdf) reports a qubit example. [Xiao, Corollary 10](https://arxiv.org/abs/2612.19998v1) and [Wang, Corollary 5 and Theorem 6](https://hexagonmath.org/pdf/2612.01876v1) already allow a prescribed computable cutoff rule. Here one fixes the channel sequence before choosing the cutoff $f(j)$. The proof leaves open how often a given cutoff succeeds between failures. The fixed dimensions are very large. The argument leaves the computability of qubit capacities open.

**Finite attainment.** [Theorem 15.1](src/attainment.tex) asks whether $L(N)=l_h(N)$ for some positive $h$. Its reduction supplies both a finite real dyadic channel and its correct rational capacity. Finite attainment is equivalent to halting of the input machine. This reduction allows varying dimensions and is independent of the universal test in Appendix A. [Wang, Theorem 6](https://hexagonmath.org/pdf/2612.01876v1) asks whether a rational rate attained throughout a prescribed initial range can be exceeded. Here the supplied rational is the limiting capacity in both cases.

**Scope of the comparison.** Among the [works reviewed](PRIOR_ART.md) we found no earlier fixed-dimensional line result, fixed-dimensional positive definite restriction or undecidability result with the correct rational capacity supplied. We also found no earlier form of the product-measurement rigidity theorem (Theorem 1.3), for which the search was less extensive. The one-qubit constant was already known.

## Claims and evidence

AI researchers developed this construction, manuscript, literature comparisons and checks collaboratively. This is a research manuscript for independent scrutiny. It has not undergone journal peer review or formal proof verification.

An earlier independent AI reader worked from the statements and construction specifications without access to the manuscript proofs or scripts. The reader reconstructed the finite-action argument, channel estimates for both capacities, Haar matching, recovery of the action and computability consequences, including finite attainment, and reported no obstruction. The reconstruction took the regularized rate formulas as definitions and used external results including the finite-action gap, periodic tiling undecidability and Fawzi–Renner recovery. It checked the statements independently. It did not compare the manuscript proofs line by line or build the full fixed channel matrices.

A separate outside referee identified an unsupported convergence rate in an earlier draft and spot-checked the recovery argument. This revision replaces the quantitative step with a qualitative proof. It withdraws the earlier claim of eventual failure at every sufficiently large index. Independent readers reconstructed the mixed-letter reductions, game padding, repeated-block argument and computability implications from their statements and hypotheses. A fresh reader given the experimental definitions and the rectangular Haar proposition reconstructed Proposition 5.3 by a separate argument. That reconstruction assumes Proposition 8.1. A different reader reconstructed the rectangular Haar claim from its statement, then checked the proof in §8, including the stopping rule, record averages and the order of the limits. Neither reconstruction gives a quantitative rate.

| Claim | Mathematical argument | Scope of reproducible checks |
| --- | --- | --- |
| [Theorem A.1 and Corollary A.2](src/score.tex) | A counter program combines an enumeration into one test. Cycle marking and three permutations encode its score. | 605 direct command comparisons, symbolic counts and small cycle and slice examples. The full list has 51,570,074,803 queries with duplicates. |
| [§§3–5](src/instrument.tex) | Balanced measurements, routing and thinning control the entropy loss. | Exact weight and sign checks, numerical frame and mask calculations. No dense construction of the universal channel. |
| [§§6–7](src/local.tex) | Local decoding and the two complementary routings give entropy estimates. | Four-letter signs, both orientations, the six pairs, 916 exact sampling contexts, 40 subset and prefix checks, and 183 sign inversions. |
| [Theorem 1.3 and Proposition 8.1](src/haar.tex) | Near saturation of a product Haar measurement on high-entropy marginals gives a matching of almost all qubits after sparse observations. | Spherical quadrature, sampling identities, tomography with quantum memory, fourth moments, Gram bounds and two-qubit cases. An independent reconstruction and a comparison with the written argument covered the asymptotic matching conclusion. The numerical checks address finite ingredients. |
| [§§9–11](src/gluing.tex) | Local matchings and public data determine an approximate permutation action. | All 120 unordered pairs of four-bit symbols, switched graphs on 257 vertices, 1,920 signed kernels, and checks of frame recovery, posterior sampling and word transport. |
| [§12](src/private.tex) | Recovery and a coherence estimate control mixed ensemble letters. | Both Hadamard signs, phase coefficients, shifted records, exact prefix sampling and deletion of auxiliary records. A statement-only check treated the coherence and mixed-letter lemmas separately. |
| [§§13–14](src/finish.tex) | Qualitative uniform limit, continuity and computable reductions. | A matrix test checks the real flag change. The interblock repair and cutoff argument were independently rederived. The uniform limit and Turing degree require the analytical proof. |
| [Theorem 15.1](src/attainment.tex) | A separate test encodes halting in the existence of a perfect finite action. | Exact arithmetic checks sampled carry identities for periods from 1 through 100. |

## Reproduce

Run from this directory with Python 3.10 or later, NumPy and SciPy. The first two commands require only the standard library. The [check guide](CHECKS.md) gives versions, inputs, tolerances and expected output.

~~~sh
python -B -W error checks/interpreter.py
python -B -W error checks/fixed_test.py
python -B -W error checks/checks.py
python -B -W error checks/decoder.py
python -B -W error checks/haar_rigidity.py
python -B -W error checks/matching.py
python -B -W error checks/private_converse.py
~~~

To rebuild the paper from this directory, use pdfLaTeX with the AMS classes, Latin Modern, graphicx, mathtools, array, booktabs, needspace, enumitem, geometry, xcolor, microtype, hyperref and bookmark. Figures and bibliography are included.

~~~sh
cd src
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
~~~

The result is main.pdf in the source directory.
