# An exponential strong converse for one-way entanglement distillation

[Paper](one-way-distillation-strong-converse.pdf) · [LaTeX](src/main.tex) · [Prior work by result](PRIOR_ART.md) · [Proof checks and finite tests](CHECKS.md)

## Abstract

For every finite-dimensional bipartite state, the unconditional overlap with a maximally entangled target decays exponentially at any fixed rate above one-way distillable entanglement. At fixed positive overlap the excess yield is at most of order $\sqrt n$ on $n$ copies. The proof represents the source by a channel acting on half of a purification. It identifies the distillation rate with regularized coherent information at a prescribed mean input, then gives a channel bound that keeps track of all outcomes of Alice’s instrument.

## Main results

Alice and Bob receive $n$ independent copies of $\omega_{RB}$. Alice can send unlimited classical information to Bob. There is no backward link or shared auxiliary resource. The score $f$ is the squared fidelity of the unconditional output with the specified maximally entangled target of Schmidt rank $M$. Rates are in nats. Multiply rates in ebits by $\ln 2$ before substituting them.

**[Theorem 1.1](src/main.tex)** gives an explicit bound. Write $D=D_{\to}(\omega)$, let $d_B$ be Bob’s local dimension and let $\lambda$ be the smallest positive eigenvalue of Alice’s marginal. Set

$$
L=1+\ln(d_B\operatorname{rank}\omega),\qquad
g_*=\frac{\ln d_B}{\lambda},\qquad H_*=200(L^2+Lg_*)+g_*^2/2 .
$$

For every $n$ and $0<s\le1/(2L)$,

$$
f\le \exp\{-s(\ln M-nD)+H_*ns^2\}.
$$

For a positive excess rate $\Delta=(\ln M)/n-D$, use $s=\min\{\Delta/(2H_*),1/(2L)\}$. In particular the upper bound is $\exp(-n\Delta^2/(4H_*))$ for $\Delta\le H_*/L$. For fixed $0<\epsilon<1$ and all sufficiently large $n$, the condition $f\ge\epsilon$ implies $\ln M\le nD+2\sqrt{H_*n\ln(1/\epsilon)}$.

**[Theorem 1.2](src/main.tex)** gives a formula for the threshold. Let $\mathcal N$ be a channel, $\mathcal N^c$ a complementary channel, and $\omega_\sigma$ the state shared after transmitting the input part of a purification of $\sigma$. For a block state $\rho$, let $\rho_i$ be its single-site marginals. Then

$$
D_{\to}(\omega_\sigma)=
\sup_{b\ge1}\ \max_{\rho\,:\,(\rho_1+\cdots+\rho_b)/b=\sigma}
\frac{S(\mathcal N^{\otimes b}(\rho))-S((\mathcal N^c)^{\otimes b}(\rho))}{b}.
$$

This value is concave in $\sigma$ for fixed $\mathcal N$. Optimizing over the mean removes the constraint, so the standard coding theorem gives $Q(\mathcal N)=\sup_\sigma D_{\to}(\omega_\sigma)$ as a corollary. Each choice of purified single-use input is repeated independently before collective distillation. The supremum ranges over all inputs, including the maximally mixed state.

## Where the fixed source matters

The Devetak–Winter instrument formula and steering give an ensemble of inputs with exact average $\sigma^{\otimes n}$ and objective equal to average coherent information. In [Proposition 9.3](https://arxiv.org/pdf/2610.04831v1#page=42), Wilde uses the same steering correspondence for a potential bounding one-way common randomness distillation from a normalized Choi state. The objective there involves entanglement of formation.

[Section 3](src/ensemble.tex) constructs a distillation ensemble from **one correlated block constrained only by its mean one-site marginal**. After a projection and permutation average the subnormalized state is dominated by the specified product. The positive remainder completes the ensemble exactly.

In [v3, Appendix A, Theorem A.4](https://arxiv.org/pdf/1701.03081v3#page=32), Leditzky, Datta and Smith stated an $O(\sqrt n)$ upper correction for degradable states at $f\ge1/2$. Their smoothing argument requires a fixed lower bound strictly above $1/2$. The [version history and comparison](PRIOR_ART.md) explain the endpoint, the earlier channel results and why the rate threshold matters for PPT converses.

[Theorem 2.2](src/reduction.tex) puts an arbitrary Hermitian weight inside the [Cheng–Tomamichel channel variation](https://arxiv.org/abs/2609.08998v1). The weight can fail to commute with the input. [Section 4](src/variation.tex) controls the resulting conjugation, [§5](src/repair.tex) repairs each channel image, and [§6](src/decoder.tex) bounds decoding. Choosing a supporting operator on the occupied input support and averaging over all branches recovers a moment of the original product. The [comparison with earlier results](PRIOR_ART.md) also explains the role of [Tan–Tan’s sharper continuity bound](https://arxiv.org/abs/2610.25299v1).

## Claims and evidence

AI systems developed the arguments, manuscript and checks. The work has not undergone peer review or formal verification. Two AI readers independently reconstructed complementary parts from statements supplied without proofs. One derived the mean identity and used the weighted estimate as a premise for the final converse. The other derived the weighted estimate and used the mean identity as a premise for its application. The [proof checks](CHECKS.md) include alternate arguments for the discarded mass in Lemma 3.3 and the decoder inequality. The numerical script adapts tests by the second reader. The author reports that a separate Gemini 4 Neon model found no flaw in one pass over earlier notes on the mean identity, weighted variation and distillation reduction. That pass covered the notes only.

| Claim | Mathematical basis | Checks and limits |
| --- | --- | --- |
| [Theorem 1.1](src/main.tex) and [§2](src/reduction.tex) | Complete forward instrument, supporting operator, product moment and scalar variance bound | Both readers derived the reduction. An exact two-branch calculation checks averaging of moments. The exponent bound is one-sided and gives no exact dispersion. |
| [Theorem 1.2](src/main.tex) and [§2.1](src/reduction.tex) | Devetak–Winter hashing and instrument formula, steering, concavity and the quantum coding theorem | Separate derivation retains Bob’s classical outcome and treats singular inputs. No assertion of an optimal finite block length. |
| [Proposition 3.1 and Lemmas 3.2–3.3](src/ensemble.tex) | Estimation on a purification, unitary representations, invariant projection, square-root test and entropy continuity | A separate derivation uses a sum of squared generators to bound discarded weight. Exact finite examples check a projection and the arithmetic of the cap estimate. The asymptotic construction rests on the proof. |
| [Theorem 2.2](src/reduction.tex) and [Lemmas 4.1–4.2](src/variation.tex) | Two optimizing marginals, differentiation and complex powers at both signs | Separate derivation and two-site numerical comparisons with finite differences, including noncommuting weights. These tests sample the inequalities without certifying the uniform bound. |
| [Lemma 5.1 and Proposition 5.2](src/repair.tex) | Conditional entropy continuity along purifications and sequential local channels | Separate derivation, exact coefficient margins, moment and repair tests. The constants are deliberately conservative. |
| [Proposition 6.1 and Corollary 6.2](src/decoder.tex) | Adjoint decoder test, trace Hölder and scalar Jensen | Independent interpolation proof and tests with both full and embedded targets. Different channels still require a joint input optimization. |

## Reproduce

With Python and NumPy installed, run these commands from this directory.

~~~sh
python -B -W error checks/check_exact.py
python -B -W error checks/check_tilt.py
~~~

Both commands run offline. The first uses only the standard library. The reference run used CPython 3.12.10 and NumPy 2.5.5. [CHECKS.md](CHECKS.md) records the examples, exact margins, numerical tolerances and expected output.

To rebuild the 15-page paper with pdfLaTeX, use the AMS classes, Latin Modern, mathtools, needspace, geometry, xcolor, microtype, hyperref and bookmark. The bibliography is included. Run these commands from this directory.

~~~sh
cd src
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
~~~

The result is written to `main.pdf` in the source directory.
