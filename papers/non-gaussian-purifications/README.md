# Non-Gaussian purifications can use less entanglement

[Paper](non-gaussian-purifications.pdf) · [LaTeX source](src/main.tex) · [Build and checks](CHECKS.md) · [Prior work and scope](PRIOR_ART.md)

## Abstract

We give bosonic and fermionic counterexamples to [Windt, Jahn, Eisert and Hackl's Gaussian optimality conjecture](https://arxiv.org/pdf/2009.11884v3#page=27) for entanglement of purification. Each example uses 4,096 independent copies of a three-mode state. For every number of copies of the underlying family, the minimum over Gaussian purifications equals the smaller marginal entropy. An unrestricted purification can do better by using one binary record to decide which party gets the whole purifying system. The fermionic construction has even total parity.

## The state and the gap

Mix two independent thermal modes of equal mean occupation $p$ on a beam splitter. Alice gets the transmitted mode. Bob gets the reflected mode and a purification of the second input. Write $\rho$ for this state, $\omega=\rho^{\otimes 4096}$ and $g(p)$ for the one-mode entropy in nats. The cases use geometric and Bernoulli number distributions, respectively.

| Modes | $p$ | Transmission | Gaussian minimum | Certified saving over that minimum |
| --- | ---: | ---: | ---: | ---: |
| Bosons | $2$ | $7/8$ | $4096\,g(2)$ | $>0.023$ nats |
| Fermions | $1/4$ | $3040/5041$ | $4096\,g(1/4)$ | $>0.245$ nats |

**Theorem 1.1** compares $E_P(\omega)$ and $E_P^G(\omega)$ on the same state. In the number ensemble of the first input, compare its total occupation to the mean. The purification puts an orthogonal record of the outcome at each end. Alice holds the remaining label on the high branch and Bob holds it on the low branch. This costs at most $\ln 2$ nats for the record. The difference in the two conditional entropy bounds pays for the record and leaves the strict savings above.

**Theorem 1.2** gives the Gaussian minimum for every positive integer $n$ and the entire parameter family in Section 1. With $\epsilon=+1$ for bosons and $-1$ for fermions, let $0<t<p$ solve $t(1+\epsilon t)=(1-\eta)p(1+\epsilon p)$, where $\eta$ is the transmission. Then
$$
E_P^G(\rho^{\otimes n}) = n\min\{g(p),2g(t)\}.
$$
The lower bound allows Gaussian mixing of all the purifiers with any finite number of added Gaussian modes. Fermionic subsystems are mode subsystems with signed exchanges. The paper gives an upper bound on the unrestricted minimum. It makes no claim that 4,096 is the smallest possible copy count or that unrestricted entanglement of purification is nonadditive on this family.

**Corollary 6.1** also gives faithful examples. Mix each physical mode locally with an independent thermal mode of mean 1/4. The strict inequality persists for all sufficiently small positive noise strengths. The argument establishes existence without giving a numerical noise threshold.

## What was checked

| Claim | Analytic review | Executable checks and scope |
| --- | --- | --- |
| Theorem 1.1 and the calculation in Section 5 | Separate statement-only reconstructions of the strict comparison. Independent checks of both thermal slopes and the exact point-mass formulas. | **verify_thresholds.py** encloses both gains by rational arithmetic. It does not construct a 4,096-copy matrix. |
| Theorem 1.2 and Lemma 2.1 | Independent derivations checked the entropy integrals, the full Gaussian purification freedom, added vacua, the compression inequality and the cancellation at zero for fermions. | **compression.py** tests 927 splits and 4,176 determinant comparisons per statistic, with controls. All-mode coverage comes from the proof. |
| Lemma 4.1 and the branch calculation | Independent derivations using thermal normal modes and quadratic expectations. The parity signs and fixed physical marginal were examined separately. | **fermion_flags.py** implements the signed transformations for one to five copies, including a deliberately unsigned control. |
| Remark 4.2 | The alternative encoding of the record by disjoint word sets was checked analytically. | The packaged script uses the explicit flags. |
| Corollary 6.1 | Independent checks of the limiting argument at fixed physical mode counts and of the local thermal dilations. | This is an analytic stability statement. |

## How this work was produced

An AI mathematics research session developed the argument and wrote the manuscript. Separate AI workers were asked to reconstruct claims from their statements, seek counterexamples, verify the arithmetic and examine the full argument. The cited sources and nearby results were checked for scope. The paper has not undergone journal peer review or formal verification. No outside-model review is claimed.

The three checking programs and their expected output are documented in [CHECKS.md](CHECKS.md). They require Python 3.10 or later. The two matrix tests also use NumPy. The paper builds with pdfLaTeX.
