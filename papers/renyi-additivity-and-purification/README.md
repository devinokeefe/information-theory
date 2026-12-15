# Additivity of doubly minimized sandwiched Rényi mutual information and Rényi entanglement of purification

[Paper](renyi-additivity-and-purification.pdf) · [LaTeX](src/main.tex) · [Prior work](PRIOR_ART.md) · [Checks and expected outputs](CHECKS.md) · [Precision calculations](checks/precision.md)

## Abstract

At order $3/5$ the two-qubit state $(9\Phi_++\Phi_-)/10$ violates additivity of doubly minimized sandwiched Rényi mutual information on **two copies**. A rational certificate bounds all complex one-copy inputs. We determine the full one-copy optimum for biased mixtures of these Bell states. Violations exist for every $1/2\le\alpha<2/3$. The interior proof uses additional classical registers and the endpoint uses a state of local dimension 18. For maximally correlated states we compute the regularized value, characterize finite attainment and identify a logarithmic correction. The different Bell mixture $(3\Phi_++\Phi_-)/4$ has this correction throughout the open interval and is additive at $1/2$.

The dimension-18 state separates entanglement generation from transmission on two uses of a channel whose one-use fidelities agree. For each finite $p_0>1$ there exists a finite real rational state violating additivity of Rényi entanglement of purification on two copies for every $p\ge p_0$, including infinity. The simultaneous conclusion over **all** orders is conditional on two external results.

## Which state gives which result?

Write $I_\alpha$ for the minimum sandwiched divergence to the product of **two free** local densities. Let $F_\alpha=\exp(-(1-\alpha)I_\alpha)$ for orders below one. Each side may correlate its own copies. The Bell projectors $\Phi_\pm$ correspond to $(|00\rangle\pm|11\rangle)/\sqrt2$.

| State | Scope |
| --- | --- |
| [Bell weights $9/10,1/10$](src/small.tex), local dimension 2 | At $\alpha=3/5$, testing both local pairs with $\operatorname{diag}(27,1,1,27)/56$ gives $F_1^2<0.47266<0.47367<F_2$, where the subscripts denote copy number. No auxiliary registers are used. |
| [Bell weights $3/4,1/4$](src/decoupling.tex), local dimension 2 | Every finite per-copy value strictly exceeds the limit for $1/2<\alpha<2/3$. The first improving length is unknown. The reported two-copy searches found no improvement. At $\alpha=1/2$, $F_{1/2}(\rho^{\otimes n})=2^{-n/2}$ exactly for all $n$. |
| [Flagged Bell blocks](src/twocopy.tex) | For each interior order some rational choice of bias and sufficiently large finite local registers gives a two-copy violation. The transition bias and size in this proof are implicit. |
| [Explicit block table](src/half.tex), local dimension 18 | At $\alpha=1/2$ the maximum squared fidelity $g=F_{1/2}^2$ with a product state satisfies $g(\rho^{\otimes2})>g(\rho)^2$. This example also supplies the channel in Section 7. |
| [Seven-label construction](src/purification.tex) | One state for a prescribed interval $[p_0,\infty]$. At infinity $E_{P,\infty}=-\log g=I_{1/2}$. This gives another violation at order one half. The dimension estimates below are extrapolations, separate from the proof. |

[Li and Yao, Eq. (21) and the discussion after Eq. (54)](https://arxiv.org/pdf/2209.00554v5#page=13) use the two-free-factor quantity. Their Eq. (23) prescribes one marginal. The two-copy results contradict the conjecture for the former throughout the interval below $2/3$. [Burri, Theorem 3(d), p. 4122](https://doi.org/10.1109/TIT.2026.3677886) proves the complementary additivity range $[2/3,\infty]$. [Rubboli et al., §IV.D.2](https://arxiv.org/pdf/2611.08254v1#page=46) ask whether this extends below $2/3$. [He’s small-order examples](https://doi.org/10.5281/zenodo.25058379) concern Petz divergence.

[Vuong, Corollary 1.2](https://doi.org/10.5281/zenodo.25179211) gives additivity of purification for $p\ge1$ with a binary classical–quantum factor and an arbitrary partner. This overlaps with Proposition 8.1 at $I_{1/2}=E_{P,\infty}$. In Theorem 9.1 each copy is entangled, as local selection of the minus block leaves a Bell state. [Prior work](PRIOR_ART.md) also distinguishes the established product-fidelity optimization from the two-copy violation and explains why ordinary output-norm counterexamples do not by themselves imply a purification gap.

### Finite lengths and the operational statement

For any unequal positive weights and $1/2<\alpha<2/3$, Theorem 1.2 gives a strictly positive excess

$$
 I_\alpha(\rho^{\otimes n})-nI_\alpha^\infty(\rho)
   =\frac{\alpha}{2(1-\alpha)}\log n+O(1).
$$

The coefficient is an analytic result. Numerical one-sided estimates at finite lengths cannot establish it. Theorem 4.1 identifies the cutoff error $(\log n)/(2n)+O(1/n)$ for the standard and catalytic decoupling exponent in the stated open rate interval. The cutoff truncates the infimum inside the variational formula. The physical protocol has no corresponding finite-length restriction. Section 4.2 tracks the optimization, fidelity square and rate units in Li and Yao’s Theorem 8.

### Dependence of the all-orders statement

Theorem 9.1 above one is independent of the following papers. [Corollary 10.1](src/allorders.tex) for finite ancillary dimensions of arbitrary size is **conditional** on

- [Negari and Baghali Khanian, Theorem 2](https://arxiv.org/pdf/2608.28897v1) for $0<p<1$.
- [Baghali Khanian and Negari, Propositions III.1 and IV.3](https://arxiv.org/pdf/2610.03630v1) at singlet weight $1/64$ and order one. They leave the two-copy question open. Section 10 deduces a two-copy gap for a **grouped** state at some unspecified dyadic length. [Xie’s three-outcome example](https://doi.org/10.5281/zenodo.23935499) is separate and supplies no premise here.

The proposed order-one argument of [Krohn-Grimberghe](https://arxiv.org/pdf/2609.29539v1) is excluded because Proposition D.1 of the second paper gives a counterexample to its Lemma 2. The rational order-zero example is given directly in Section 10.3.

## Claims and checks

All claims received internal proof review. “Re-derived” below means that a separate AI reader reconstructed the argument from the statement and the necessary inputs without the supplied proof or its check scripts. A further adversarial review examined the written proofs. The [checks](CHECKS.md) separate exact rational certificates from numerical searches.

| Claim | What was checked |
| --- | --- |
| [Section 1.1](src/small.tex) | The unflagged two-qubit certificate was independently derived and the rational inequalities were checked by [small.py](checks/small.py). The one-copy bound in this proof is deliberately looser than Appendix A. |
| [Theorem 1.1](src/intro.tex) and [Lemma 5.1](src/twocopy.tex) | The interior transition and parity construction were re-derived. Exact checks test an illustrative diagonal model and character counts. The finite flags and full-rank perturbation follow analytically. |
| [Section 6](src/half.tex), endpoint of Theorem 1.1 | Independent [second argument](checks/endpoint.md) and two sets of exact block checks. At $L=10^9$ the spectral margin is $8/625$ and the net signed coefficient is $-7/11000$ in the paper’s proof. The positive two-copy improvement uses $t=1/10$. |
| [Theorem 1.2](src/intro.tex) and [its proof](src/decoupling.tex) | The limiting value and logarithmic excess were re-derived. The tilted law and finite identities were checked on examples. No numerical determination of the asymptotic correction is claimed. |
| [Theorem 2.1 and Lemma 2.2](src/limit.tex) | Statement-only derivation of the interpolated upper bound, sampling argument and endpoint equalities. Bell and trine examples check finite algebra. The auxiliary multiplicativity also follows from Rubboli and Tomamichel. |
| [Theorem 3.1 and Lemma 3.2](src/dichotomy.tex) | The finite basis criterion, convex hull criterion and band estimates were re-derived. The trine example has bounded excess without finite attainment. The Gram calculations are finite checks. |
| [Theorem 4.1](src/decoupling.tex) | The rate interval and cutoff analysis were re-derived under Li and Yao’s exponent formula. The source conventions were compared directly. A finite check tests one exponent identity and prefactor. |
| [Proposition 7.1](src/generation.tex) | The generation identity and transmission multiplicativity were re-derived, using the endpoint optimum for the application. The numerical checks concern its underlying state. |
| [Proposition 8.1 and Section 8.2](src/cq.tex) | The same-side classical–quantum case and the known positive range were re-derived or checked against the cited theorems. A four-letter example checks gradients and 16 pairs. |
| [Theorem 9.1 and Lemmas 9.2–9.3](src/purification.tex) | The passage from the ensemble to a finite bipartite state was independently reconstructed assuming the ensemble bound and trial gain. The written proof received an adversarial review. Character sums, Gram identities, coefficient bounds and independent-label comparisons were checked separately. The supremum over arbitrary ancillary dimensions is analytic. A separate statement-only check re-derived the comparison between ordinary and marginal-constrained norms for PPT channels. |
| [Conditional Corollary 10.1](src/allorders.tex) | The direct sum, continuity and finite-cover argument were reconstructed given Theorem 9.1 and both named external inputs. The rank-three amplitude at zero and the sign at $1/64$ were checked exactly. |
| [Theorem A.1](src/axial.tex) | The scalar reduction, optimizer and threshold were re-derived. Exact rational brackets cover two specializations. Direct complex tests and a grid cover 120 law/order pairs. |

**Separate model reviews.** Claude reviewers used their own code on earlier statements. For the $3/4,1/4$ mixture one reviewer reported gains over the one-copy baseline at 15 orders from 0.501 to 0.6666 with lengths from 3 to 92, and no two-copy gain within $10^{-14}$ in the tested cases with up to 3,021 restarts. These are reported finite tests. The one-copy global optimum is proved in Appendix A. The same reviewer checked the dimension-18 blocks, partial traces and local expansion and tested the flagged construction. No outside review of the new two-qubit certificate or Appendix A is claimed.

For purification a separate Claude reviewer reproduced the trial gain, checked the ensemble estimate and direct-sum formula and tested finite purifiers. The finite-state argument and explicit sufficient parameters were expanded after that review. The [high-precision calculation](checks/precision.md) covers selected orders below and including $3/2$. It compares the trial with a proved one-copy upper bound in the label average. It does not optimize over purifications of a large finite state.

## Reading the purification estimates

For $p=p_0$, set $q=2p/(2p-1)$ and $g_\ast=9/50176000$. The sufficient choices in Eqs. (9.6) and (9.19) are

$$
\kappa_q=(2-2^{q/2-1})^{1/q}-1,\qquad
C_p=\frac1{4p}\left(\frac7{4q\kappa_q}\right)^{2p-1},
$$

$$
L=\max\left\{0,\left\lceil\frac{\log_2(2C_p/g_\ast)}{2p-2}\right\rceil\right\},
\qquad \varepsilon=2^{-L}.
$$

For instance, $L=15$ at $p_0=2$ and $L=28$ at $p_0=3/2$. The [interval calculation](checks/precision.md) at the second choice encloses the two-copy trial minus the square of the one-copy upper bound at about $2.90272\times10^{-24}$ for $t=1/10$. This calculation is for **two independent uniform labels**, before taking entropy logarithms.

For the **actual state**, two local registers of size $N=7^m$ determine the label by the dot product over the field of seven elements. The frequency of a label among register pairs differs from uniform by the contribution of the constant zero row. In the density matrix the probability of each register pair is instead proportional to the trace of its squared block. Equation (9.17) adds a uniform one-copy error, Eq. (9.18) accounts for the finite two-copy frequencies, and Eq. (9.20) supplies a very large sufficient size. The scripts do not build a violating array of that size.

A separate heuristic estimate of an excess near $0.8/N$ suggested local dimensions of order $10^6$ at infinity, $10^9$ at two and $10^{13}$ at $3/2$. The array for that estimate was unspecified. These figures are illustrative extrapolations without a proved upper or lower bound for the deterministic family.

## How the paper was produced

OpenAI Codex and parallel AI agents developed and tested the arguments, searched the literature, implemented the checks and drafted and revised the manuscript. The outside reviews described above were additional AI reviews. The manuscript has not been peer reviewed or formally verified.

## Build and reproduce

With pdfLaTeX and the packages in [style.tex](src/style.tex) installed, enter `src` and run the following command three times.

```sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error main.tex
```

The result is `src/main.pdf`. Compilation uses no external files beyond the supplied sources and no bibliography tool. The [reproduction guide](CHECKS.md) gives the nine Python commands, dependencies, tolerances and expected outputs. The exact and interval calculations use only the standard library. The numerical checks also use NumPy and SciPy.
