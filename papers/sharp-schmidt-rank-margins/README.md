# Sharp Schmidt-rank margins for tensor products of traceless projections

[Read the paper](sharp-schmidt-rank-margins.pdf) · [LaTeX](src/main.tex) · [Prior work by result](PRIOR_ART.md) · [Tests and expected output](CHECKS.md)

## Abstract

What fraction of the squared Frobenius norm of a rank-$r$ matrix must remain after projecting onto the traceless matrices at every tensor factor? On $n$ copies of the $d$-dimensional space, the sharp answer for $r\le d$ is $(1-r/d)(1-1/d)^{n-1}$. We determine the optimum for each list of singular values and classify the minimizers for $r<d$. At the projection point this establishes the inequality proposed by Mishra and Senthilkumar for ranks up to $d$. At $r=2$ it proves Conjecture S1 of Das, Bäuml and Horodecki. The proof constructs a decomposition of the local projection adapted to the vector being tested. Under the resulting contractions, a difference of squared norms can only increase on weighted average. We allow up to two indefinite factors in a weighted extension. A gap in the ranks of the kernel gives an exact threshold law for a class of zero-error communication problems.

## Main results

Let $T_d(X)=X-\operatorname{Tr}(X)I_d/d$. With prescribed positive singular values $s_j$, $1\le r\le d$, the minimum of $\|T_d^{\otimes n}(X)\|_2^2$ is

$$
(1-1/d)^{n-1}\left(\sum_{j=1}^r s_j^2-\frac{(\sum_{j=1}^r s_j)^2}{d}\right).
$$

- **Theorem 1.1** gives this value and the equality cases below rank $d$. Under a unit Frobenius norm and rank at most $r$, the minimum simplifies to $(1-r/d)(1-1/d)^{n-1}$.
- **Theorem 1.2** permits different local dimensions and weights. The weight is at most $1/r$ at every slot, and at most two factors can be indefinite. Section 5 applies the estimate to a chosen finite distillation horizon.
- **Theorem 6.1** classifies every nonzero element of the kernel of rank below $2d-2$ for $d\ge3$. Its rank is $d$. The next value $2d-2$ occurs for $n\ge2$.
- **Theorem 7.1** determines the classical and quantum code sizes of the stated product graphs with a noiseless auxiliary system of dimension $k<2d-2$.

The rank minimum is elementary for $n=1$, $r=1$ and $r=d$. Earlier results cover $n=2$ and also $n=3$ at rank two. The [comparison with earlier work](PRIOR_ART.md) separates those cases from the fixed-spectrum assertion and its equality conditions. [Mishra and Senthilkumar, §5](https://github.com/anshM123/werner-npt-research/blob/c412831f7315417ff925166564a3caf3ccf46efb/first-order-bound/paper/main.pdf) proposed the fixed-spectrum inequality without a rank restriction. Theorem 1.2 covers their range $0\le t\le1/d$ when $t\,\mathrm{rank}(X)\le1$. The unrestricted-rank question remains open here. Theorem 1.1 answers Conjecture S1, the first part of Open Problem S5 in [Das, Bäuml and Horodecki](https://arxiv.org/pdf/2612.02372v1#page=39). The general Werner-state minimum with arbitrarily many indefinite factors remains outside the result.

## How this work was produced

AI researchers developed the arguments, manuscript and code in a collaborative research session. Internal review compared the proofs with independent derivations by a fresh reader in the same model family. A different reader received the numerical statements without the proofs or existing scripts and wrote [a separate implementation](checks/replicate.py). The literature review compared the complete cited texts and the nearest related work. The manuscript has not undergone journal peer review or formal proof verification.

The outside-model column summarizes a Claude review reported by the project owner. That reviewer wrote independent code from the statements and also read the argument. The report describes about 24,000 minimizations and 22,600 fixed-spectrum runs over $d=2,\ldots,7$, up to eight copies and ranks through $d$, plus 46 heterogeneous cases. The stated minimum was attained, with no smaller value detected beyond roundoff of about $10^{-14}$. For $n\ge3$ and $2\le r<d$, local search and a proof read do not give a global numerical certificate. The outside code is not distributed here.

## Claims and checks

All results below are unconditional within their displayed hypotheses. A numerical check covers only its tested cases. A blank outside review is indicated by a dash.

| Claim | Internal mathematical review | Fresh numerical replication | Outside model |
| --- | --- | --- | --- |
| Theorem 1.1 · fixed spectrum and equality | Proof read and statement-only derivation | 1,643 equal-dimension tests, rank bounds, exact cases and equality diagnostics | Claude, no failure reported |
| Theorem 1.2 · different factors | Proof read and statement-only derivation | 505 product tests, including 291 with two indefinite factors | Claude, 46 cases |
| Lemma 2.1 and Corollary 2.2 · local rule | Statement derivation, phase enumeration and exact zero-trace tests | Consequences tested | Exposition feedback on the phase average |
| Lemma 3.1 · two factors | Known estimate of Mishra and Senthilkumar, independently rederived | Two-slot restrictions tested | — |
| Proposition 5.1 · spectral perturbation | Spectral proof, example and rational arithmetic through horizon 50 | — | — |
| Theorem 6.1 and Lemma 6.2 · rank gap | Independent derivation and explicit rank checks | Rank-$d$ witnesses | Claude, consistent |
| Theorem 7.1 and (7.3) · noiseless assistance | Independent derivation, code examples and projection checks | — | — |

## Reproduce

Run the following from this directory using Python 3.12 and NumPy. The tested versions were CPython 3.12.10 and NumPy 2.4.6. Use normal assertions.

```sh
python -B checks/checks.py
python -B checks/phase_edges.py
python -B checks/replicate.py
```

Each command should exit with code 0. [Expected output and numerical limits](CHECKS.md) includes the exact rational comparisons, signed floating-point margins and case definitions.

To rebuild the paper, use pdfLaTeX with AMS classes, Latin Modern, mathtools, geometry, microtype, enumitem, booktabs, needspace, xcolor, hyperref and bookmark. The bibliography is embedded. From this directory run

```sh
cd src
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
```

The result is `src/main.pdf`. A clean build has 11 pages and no unresolved references.
